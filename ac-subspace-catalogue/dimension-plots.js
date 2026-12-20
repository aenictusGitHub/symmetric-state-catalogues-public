/* Optional, file:// compatible SVG plots of rigorous AC-subspace dimensions. */
(() => {
  'use strict';
  const ns = 'http://www.w3.org/2000/svg';
  const green = '#215e50', purple = '#70508f', grey = '#697272', ink = '#263d37';
  const palette = ['#b56323','#287698','#984469','#486235','#7162b2','#8e7040','#25675e','#9f4943'];
  const attr = (node,key,value) => node.setAttribute(key,String(value));
  function svg(parent,name,attrs,text){
    const node = document.createElementNS(ns,name);
    for(const [key,value] of Object.entries(attrs)) attr(node,key,value);
    if(text != null) node.textContent = text;
    parent.append(node);
    return node;
  }
  function line(parent,a,b,stroke,width=1,extra={}){
    svg(parent,'line',{x1:a.x,y1:a.y,x2:b.x,y2:b.y,stroke,'stroke-width':width,...extra});
  }
  function label(parent,x,y,text,anchor='middle',size=12,fill=grey){
    return svg(parent,'text',{x,y,fill,'font-size':size,'text-anchor':anchor},text);
  }
  const key = e => e.n+'-'+e.t;
  const describe = e => e.upper===0 ? 'k = 0' : e.lower===e.upper ? 'k = '+e.lower : e.lower+' ≤ k ≤ '+e.upper;
  const ticks = (min,max,target) => {
    const gap = Math.max(1,(max-min)/target), base = 10**Math.floor(Math.log10(gap));
    const step = [1,2,3,5,10].find(d=>d*base>=gap)*base;
    const values=[];
    for(let i=Math.ceil(min/step)*step;i<=max;i+=step)values.push(i);
    if(!values.length)values.push(min);
    return values;
  };

  const lower=window.ACBounds?.lowerSeries;

  function init(data,onSelect){
    const panel=document.getElementById('dimension-plots');
    if(!panel || !window.ACBounds)return;
    const $=id=>document.getElementById('acp-'+id);
    const entries=new Map(data.entries.map(e=>[key(e),e]));
    const all=[{id:'best',label:'Best general upper bound',upper:window.ACBounds.best},
               ...lower, ...window.ACBounds.series];
    const curves=all.map((c,i)=>({...c,color:palette[i%palette.length],
      dash:['','7 3','2 3','8 3 2 3','4 3'][Math.floor(i/palette.length)+(i%3)],
      evaluate:c.lower||c.upper}));
    const checked=new Set(['best','construction']);
    const host=$('plot'),value=$('value'),angle=$('angle'),fixed=$('fixed');
    const nsizes=data.numbers, orders=data.orders;
    const defaults=['best','construction','molien','packing','casimir','schmidt'];
    const extra=document.createElement('details');
    extra.innerHTML='<summary>More upper bounds</summary>';
    const controls=new Map();
    for(const c of curves){
      const option=document.createElement('label');
      const input=document.createElement('input');
      input.type='checkbox';input.value=c.id;input.checked=checked.has(c.id);
      input.addEventListener('change',()=>{
        if(input.checked)checked.add(c.id);else checked.delete(c.id);
        draw();
      });
      option.append(input);
      const sample=svg(option,'svg',{viewBox:'0 0 23 10',width:23,height:10,'aria-hidden':'true'});
      line(sample,{x:0,y:5},{x:23,y:5},c.color,2,{'stroke-dasharray':c.dash||'none'});
      option.append(c.label+(c.lower?' (lower)':''));
      (defaults.includes(c.id)?$('curves'):extra).append(option);
      controls.set(c.id,input);
    }
    $('curves').after(extra);
    const formulas=$('formulas').querySelector('div');
    const help=document.createElement('p');
    help.textContent='Best general upper bound takes the minimum of all applicable upper bounds below, including unchecked ones. Individual certificates can be sharper.';
    formulas.append(help);
    for(const c of [...window.ACBounds.series,...lower]){
      const row=document.createElement('div');row.className='acp-equation';
      const link=document.createElement('a');link.href='#proof-'+c.proofId;link.textContent=c.label+' ↘';
      const eq=document.createElement('div');eq.className='acp-eq';eq.dataset.tex=c.formula;eq.textContent=c.formula;
      row.append(link,eq);
      if(c.id==='construction'){
        link.textContent='Second-order constructions ↘';
        const first=link.cloneNode();first.href='#proof-first-order-optimality';first.textContent='First-order maximum ↘';
        const formula=eq.cloneNode();formula.dataset.tex=String.raw`K(N,1)=\lfloor N/3\rfloor+1,\quad N\ge4`;formula.textContent=formula.dataset.tex;
        row.prepend(first,formula);
      }
      formulas.append(row);
    }
    let current,mode='n',drawing,visible=[],drag=null,staleClick=false,frame=0;
    const isSpace=()=>mode==='xyz';
    const switchAxis=()=>{
      for(const b of panel.querySelectorAll('[data-mode]'))attr(b,'aria-pressed',mode===b.dataset.mode);
      fixed.hidden=isSpace();
      panel.querySelector('.acp-orbit').hidden=!isSpace();
      if(!isSpace()){
        fixed.querySelector('span').textContent=mode==='n'?'Order t':'Qubits n';
        value.replaceChildren(...(mode==='n'?orders:nsizes).map(i=>new Option(i,i)));
        value.value=mode==='n'?current.t:current.n;
      }
    };
    function sync(e){
      if(!e || current===e)return;
      current=e;
      if(panel.open){switchAxis();draw();}
    }
    function choose(e,focus=false){
      if(e)onSelect(e,focus);
    }
    for(const b of panel.querySelectorAll('[data-mode]'))b.addEventListener('click',()=>{
      mode=b.dataset.mode;switchAxis();draw();
    });
    value.addEventListener('change',()=>{
      const k=mode==='n'?'t':'n',v=Number(value.value);
      const matches=data.entries.filter(e=>e[k]===v);
      const distance=e=>Math.abs(e[mode]-current[mode]);
      choose(matches.sort((a,b)=>distance(a)-distance(b))[0]);
    });
    const schedule=()=>{if(!frame)frame=requestAnimationFrame(()=>{frame=0;draw();});};
    angle.addEventListener('input',schedule);
    $('reset').addEventListener('click',()=>{angle.value=-26;draw();});
    panel.addEventListener('toggle',()=>{if(panel.open){switchAxis();draw();}});
    if(window.ResizeObserver)new ResizeObserver(schedule).observe(host);
    else window.addEventListener('resize',schedule);
    // Only the analytical curves are evaluated between catalogue records.
    function draw(){
      if(!panel.open || !current || host.clientWidth<1)return;
      const space=isSpace(),byN=mode==='n';
      const w=Math.max(host.clientWidth,252);
      const h=space?Math.min(560,Math.max(385,w*.61)):Math.min(410,Math.max(288,w*.45));
      const compact=w<500;
      visible=data.entries.filter(e=>space || (byN?e.t===current.t:e.n===current.n));
      const last=byN?Math.max(...visible.map(e=>e.n)):Math.min(current.n,Math.max(...orders));
      const a=byN?current.t:1, b=byN?($('full').checked?100:Math.max(last,current.t+1)):last;
      $('span').hidden=!byN;
      visible.sort((a,b)=>a.n-b.n || a.t-b.t);
      const domain=space?visible:Array.from({length:b-a+1},(_,i)=>byN?{n:a+i,t:current.t}:{n:current.n,t:a+i});
      const active=[];
      let peak=Math.max(1,...visible.map(e=>e.upper));
      for(const c of curves){
        const points=domain.map(e=>({e,k:c.evaluate(e.n,e.t)}));
        const available=points.some(p=>p.k!==null);
        const box=controls.get(c.id);
        box.disabled=!available;
        box.checked=available && checked.has(c.id);
        box.parentNode.toggleAttribute('data-off',!available);
        box.parentNode.title=available?'':'Does not apply in this view';
        if(available && checked.has(c.id)){
          active.push({...c,points});
          peak=Math.max(peak,...points.map(p=>p.k??0));
        }
      }
      const graph=svg(document.createDocumentFragment(),'svg',{xmlns:ns,width:w,height:h,
        viewBox:'0 0 '+w+' '+h,tabindex:0,'font-family':'Arial, sans-serif',role:'group',
        'aria-label':(space?'3D dimension plot':byN?'Dimension by qubit number at order '+current.t:'Dimension by order at '+current.n+' qubits')+'. Arrow keys select a record. Enter opens it.'});
      if(space)attr(graph,'data-space','true');
      const title=space?(compact?'Dimension k by n and t':'Dimension k by qubit number n and order t'):byN?'Dimension k  ·  t = '+current.t:'Dimension k  ·  n = '+current.n;
      svg(graph,'title',{},title);
      label(graph,4,17,title,'start',compact?14:16,ink).setAttribute('font-family','Georgia, serif');
      const gridColor='#dfe3da';
      let project;
      if(!space){
        const left=compact?33:47,right=w-17,bottom=h-46,top=39;
        const x=i=>b===a?(left+right)/2:left+(i-a)*(right-left)/(b-a);
        const y=k=>bottom-(bottom-top)*k/peak;
        project=(e,k)=>({x:x(e[mode]),y:y(k),z:0});
        for(const v of ticks(0,peak,7)){
          line(graph,{x:left,y:y(v)},{x:right,y:y(v)},v===0?'#99a79e':gridColor);
          label(graph,left-10,y(v)+4,v,'end');
        }
        line(graph,{x:left,y:top-2},{x:left,y:bottom},'#99a79e');
        const xs=ticks(a,b,Math.max(3,Math.floor((right-left)/34)));
        for(const i of xs){
          line(graph,{x:x(i),y:bottom},{x:x(i),y:bottom+5},'#99a79e');
          label(graph,x(i),bottom+19,i);
        }
        label(graph,(left+right)/2,h-4,byN?'Qubits n':'AC order t','middle',13,ink);
        const cx=x(current[mode]);
        line(graph,{x:cx,y:top-5},{x:cx,y:bottom},'#9986ad',1.25,{'stroke-dasharray':'3 4'});
      }else{
        // Orthographic projection. Keep the vertical k-axis fixed while orbiting.
        const theta=Number(angle.value)*Math.PI/180;
        const c=Math.cos(theta),s=Math.sin(theta);
        const xScale=(w-(compact?91:123))/(Math.abs(c)+.65*Math.abs(s));
        const depth=(h-108)*.39/(Math.abs(s)+.65*Math.abs(c));
        const height=(h-108)*.61;
        project=(e,k)=>{
          const u=(e.n-1)/99-.5,v=.65*((e.t-1)/12-.5),z=s*u+c*v;
          return {x:w/2+5+xScale*(u*c-v*s),y:h-51-(h-108)*.195-z*depth-height*k/peak,z};
        };
        const at=(n,t,k=0)=>project({n,t},k);
        const nEdge=s>0?1:100,tEdge=c>0?1:13;
        const nBack=101-nEdge,tBack=14-tEdge;
        const corner=at(nEdge,tBack);
        const flip=corner.x<w/2?-1:1;
        const grid=(p,q)=>line(graph,p,q,gridColor);
        const floor=[at(1,1),at(100,1),at(100,13),at(1,13)];
        svg(graph,'polygon',{points:floor.map(p=>p.x+','+p.y).join(' '),fill:'#f6f7f1',stroke:'#c3cdbf'});
        for(const v of ticks(0,peak,5)){
          const p=at(nEdge,tBack,v);
          grid(p,at(nBack,tBack,v));grid(at(nBack,tBack,v),at(nBack,tEdge,v));
          label(graph,p.x+flip*10,p.y+4,v,flip<0?'end':'start',11);
        }
        line(graph,corner,at(nEdge,tBack,peak),'#92a59a');
        label(graph,corner.x,at(nEdge,tBack,peak).y-10,'k','middle',14,ink);
        for(const n of compact?[20,60,100]:[1,20,40,60,80,100]){
          const p=at(n,tEdge);
          grid(p,at(n,tBack));
          if(n!==nEdge)label(graph,p.x+(tEdge===1?1:-1)*s*15,p.y+17,n,'middle',11);
        }
        for(const t of compact?[1,7,13]:[1,4,7,10,13]){
          const p=at(nEdge,t);
          grid(p,at(nBack,t));
          if(t!==tBack)label(graph,p.x+(nEdge===1?-1:1)*c*17,p.y+13,t,'middle',11);
        }
        const midN=at(50,tEdge),midT=at(nEdge,7);
        label(graph,midN.x+(tEdge===1?1:-1)*s*30,midN.y+35,'n','middle',15,ink);
        label(graph,midT.x+(nEdge===1?-1:1)*c*34,midT.y+30,'t','middle',15,ink);
      }

      for(const curve of [...active].reverse()){
        const {points,color,dash}=curve;
        const path=[],singles=[];
        let last=null;
        for(let i=0;i<points.length;i++){
          const {e,k}=points[i];
          if(k===null){last=null;continue;}
          const p=project(e,k);
          if(space){
            // A theoretical value at a sampled pair, with no interpolation.
            svg(graph,'rect',{x:p.x-2.6,y:p.y-2.6,width:5.2,height:5.2,fill:'none',stroke:color,'stroke-width':1.2});
          }else{
            if(last)path.push('H'+((p.x+last.x)/2)+' V'+p.y+' H'+p.x);
            else{
              path.push('M'+p.x+' '+p.y);
              if(points[i+1]?.k==null)singles.push(p);
            }
            last=p;
          }
        }
        if(!space){
          svg(graph,'path',{d:path.join(' '),fill:'none',stroke:color,'stroke-width':1.9,'stroke-dasharray':dash||'none','stroke-linejoin':'round'});
          for(const p of singles)svg(graph,'rect',{x:p.x-4,y:p.y-4,width:8,height:8,fill:'none',stroke:color,'stroke-width':1.7});
        }
      }

      const records=visible.map(e=>({e,lo:project(e,e.lower),hi:project(e,e.upper)}));
      records.sort((a,b)=>Number(a.e===current)-Number(b.e===current)||b.lo.z-a.lo.z);
      for(const {e,lo,hi} of records){
        const g=svg(graph,'g',{'data-pair':key(e),'aria-label':'n = '+e.n+', t = '+e.t+', '+describe(e)});
        const r=space?(compact?2.45:3.1):Math.max(1.7,Math.min(4.7,(w-54)/(b-a||1)*.39));
        const tip=['n = '+e.n+'  ·  t = '+e.t,describe(e)];
        for(const c of active){
          const k=c.evaluate(e.n,e.t);
          if(k!=null)tip.push(c.label+'   k '+(c.lower?'≥ ':'≤ ')+k);
        }
        svg(g,'title',{},tip.join('\n'));
        if(e===current){
          svg(g,'rect',{x:hi.x-r-4,y:hi.y-r-4,width:2*r+8,height:lo.y-hi.y+2*r+8,
            rx:r+4,fill:'none',stroke:ink,'stroke-width':1.6});
        }
        const circle=(p,fill,stroke,width)=>svg(g,'circle',{class:'acp-marker',cx:p.x,cy:p.y,r,fill,stroke,'stroke-width':width});
        if(e.upper===0){
          for(const d of [-1,1])line(g,{x:lo.x-r,y:lo.y-d*r},{x:lo.x+r,y:lo.y+d*r},grey,1.9,{'stroke-linecap':'round',class:'acp-marker'});
        }else if(e.lower===e.upper)circle(lo,green,'#fffdf7',1.1);
        else{
          line(g,hi,lo,purple,space?1.8:2.5);
          for(const p of [lo,hi])circle(p,'#fffdf7',purple,space?1.35:1.9);
        }
        const hit=space?4.5:Math.min(11,Math.max(3,(w-54)/(b-a||1)*.49));
        svg(g,'rect',{x:hi.x-hit,y:hi.y-hit,width:2*hit,height:lo.y-hi.y+2*hit,fill:'transparent'});
      }
      const focused=document.activeElement===drawing?.graph;
      host.replaceChildren(graph);
      if(focused)graph.focus({preventScroll:true});
      drawing={graph,w,h,title,active};
      const readout=$('readout');
      const result=document.createElement('strong');
      result.textContent='n = '+current.n+'  ·  t = '+current.t+'  ·  '+describe(current);
      const cap=document.createElement('span');
      cap.textContent='General bound  k ≤ '+window.ACBounds.best(current.n,current.t);
      const record=document.createElement('button');
      record.type='button';record.textContent='View record ↓';
      record.addEventListener('click',()=>choose(current,true));
      readout.replaceChildren(result,cap);
      const ids=current.proofIds||[];
      const relevant=window.ACBounds.series.find(b=>b.upper(current.n,current.t)===current.upper && ids.includes(b.proofId));
      const proof=current.upper===0 && ids.includes('three-copy-pure')?'three-copy-pure':
        ids[0]!=='cross-condition' && current.lower===current.upper && current.upper>0 ? ids[0] :
        ids.find(p=>p.startsWith('pure-') && !current.upper) ||
        ids.find(p=>p==='phase-triangle' || (p==='molien-constructions' && current.t===3)) ||
        relevant?.proofId || ids.find(p=>p!=='cross-condition');
      if(proof){
        const link=document.createElement('a');
        link.href='#proof-'+proof;link.textContent=current.lower===current.upper?'Proof ↘':'Bound proof ↘';
        link.title=data.proofs.find(p=>p.id===proof)?.title||'';
        readout.append(link);
      }
      readout.append(record);
      $('context').textContent=(space?'Drag horizontally to rotate. Outlined squares show bounds at catalogued pairs. ':
        'Steps and squares show analytical bounds at integer values. Data markers show catalogued pairs. ')+
        'Select a marker or use the arrow keys to inspect a record. Graphs are independent of the table filters.';
    }

    host.addEventListener('click',event=>{
      if(staleClick){staleClick=false;return;}
      const e=entries.get(event.target.closest('[data-pair]')?.dataset.pair);
      if(e && current!==e)choose(e);
    });
    host.addEventListener('keydown',event=>{
      if(event.altKey || event.ctrlKey || event.metaKey)return;
      const i=visible.indexOf(current);
      const index={ArrowLeft:i-1,ArrowRight:i+1,ArrowDown:i-1,ArrowUp:i+1,Home:0,End:visible.length-1};
      if(event.key==='Enter'){event.preventDefault();choose(current,true);}
      else if(Object.hasOwn(index,event.key)){
        event.preventDefault();
        choose(visible[Math.max(0,Math.min(index[event.key],visible.length-1))]);
      }
    });
    host.addEventListener('pointerdown',event=>{
      staleClick=false;
      if(isSpace() && event.isPrimary && event.button===0)
        drag={id:event.pointerId,x:event.clientX,angle:Number(angle.value)};
    });
    host.addEventListener('pointermove',event=>{
      if(!drag || drag.id!==event.pointerId || !isSpace())return;
      const dx=event.clientX-drag.x;
      if(!staleClick && Math.abs(dx)<4)return;
      if(!staleClick)host.setPointerCapture(drag.id);
      staleClick=true;
      const next=Math.round(drag.angle+dx*300/host.clientWidth);
      angle.value=((next+180)%360+360)%360-180;
      schedule();
    });
    for(const ev of ['pointerup','pointercancel','lostpointercapture'])window.addEventListener(ev,event=>{
      if(drag?.id===event.pointerId)drag=null;
    });

    $('save').addEventListener('click',()=>{
      if(!drawing)return;
      const {graph,w,h,active}=drawing;
      const exported=graph.cloneNode(true);
      for(const hit of exported.querySelectorAll('rect[fill="transparent"]'))hit.remove();
      exported.removeAttribute('tabindex');
      exported.removeAttribute('data-space');
      const pad=14;
      const items=[['Exact maximum',green],['Rigorous interval',purple],['No AC state',grey],
        ...active.map(c=>[c.label+(c.lower?' (lower)':' (upper)'),c.color,c.dash])];
      let y=h+24,x=5;
      for(const [i,[name,color,dash]] of items.entries()){
        const length=36+name.length*6.25;
        if(x>5 && x+length>w){x=5;y+=21;}
        const p={x:x+9,y:y-4};
        if(i===0)svg(exported,'circle',{cx:p.x,cy:p.y,r:4,fill:color});
        else if(i===1){
          line(exported,{x:p.x,y:p.y-5},{x:p.x,y:p.y+5},color,2);
          for(const dy of [-5,5])svg(exported,'circle',{cx:p.x,cy:p.y+dy,r:2.3,fill:'white',stroke:color,'stroke-width':1.4});
        }else if(i===2)label(exported,p.x,y+1,'×','middle',18,color);
        else if(isSpace() || active[i-3].id==='molien' && mode==='n')svg(exported,'rect',{x:p.x-3,y:p.y-3,width:6,height:6,fill:'none',stroke:color,'stroke-width':1.5});
        else line(exported,{x,y:y-4},{x:x+19,y:y-4},color,2,{'stroke-dasharray':dash||'none'});
        label(exported,x+24,y,name,'start',11,ink);
        x+=length;
      }
      const width=w+2*pad,height=y+2*pad;
      attr(exported,'viewBox',[-pad,-pad,width,height].join(' '));
      attr(exported,'width',width);attr(exported,'height',height);
      exported.prepend(svg(document.createDocumentFragment(),'rect',{x:-pad,y:-pad,width,height,fill:'#fffdf7'}));
      const xml=new XMLSerializer().serializeToString(exported);
      const url=URL.createObjectURL(new Blob([xml],{type:'image/svg+xml;charset=utf-8'}));
      const a=document.createElement('a');
      a.href=url;
      a.download='AC-dimensions-'+(isSpace()?'3D':mode==='n'?'t'+current.t:'n'+current.n)+'.svg';
      document.body.append(a);a.click();a.remove();
      setTimeout(()=>URL.revokeObjectURL(url),30000);
    });
    return {sync};
  }
  window.DimensionPlots={init};
})();
