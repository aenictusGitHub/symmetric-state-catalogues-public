/* Optional, file:// compatible SVG plots of rigorous AC-subspace dimensions. */
(() => {
  'use strict';
  const ns = 'http://www.w3.org/2000/svg';
  const blue='#244f9c', purple='#65509a', grey='#69788c', ink='#1c2a43';
  const barBlue='#386bc0', barFill='#d5e4fa', selectedBarBlue='#22549e', selectedBarFill='#bbd2f3';
  const rangeFill='#eee9fa', selection='#e9f1ff';
  const provedMaximum=['exact','Filled dot','Proved positive maximum'];
  const provedZero=['zero','Cross at zero','No AC subspace exists'];
  const evidence=[
    provedMaximum,
    ['lower','Solid blue','Top gives the proved lower bound'],
    ['range','Hatched extension','Top gives the proved upper bound'],
    provedZero,
  ];
  const planEvidence=[
    provedMaximum,
    ['lower','Blue roof','Darker means a larger maximum'],
    ['range','Hatched roof','Maximum still open · select a tile for its bounds'],
    provedZero,
  ];
  const boundStyles={
    best:             {color:'#a25316', dash:'none', width:2.9},
    construction:     {color:'#087268', dash:'9 4'},
    molien:           {color:'#a33566', dash:'1 4', cap:'round'},
    schmidt:          {color:'#405e30', dash:'12 4 2 4 2 4'},
    gram:             {color:'#ad4870', dash:'7 3 2 3'},
    packing:          {color:'#2467a4', dash:'4 3'},
    saturation:       {color:'#005c80', dash:'6 2 6 6'},
    casimir:          {color:'#6d3895', dash:'10 4 2 4'},
    'first-order':    {color:'#865a2a', dash:'2 3 8 3 2 5'},
    inertia:          {color:'#8a3265', dash:'3 3 3 6'},
    'spin-2':         {color:'#39716d', dash:'13 5'},
    'spin-5-2':       {color:'#8d462e', dash:'7 4 4 4'},
    'spin-3':         {color:'#4051a4', dash:'2 4 2 4 8 4'},
    'spin-3-quartic':  {color:'#6f5c2c', dash:'8 3 8 3 2 4'},
    'spin-9-2':       {color:'#4b4c7e', dash:'5 4 1 4 1 4'},
    complement:       {color:'#963947', dash:'1 3 1 6', cap:'round'},
    'odd-complement': {color:'#566373', dash:'2 5', cap:'round'},
  };
  const boundSampleWidth=42;

  function boundStroke(curve){
    return {stroke:curve.color,'stroke-width':curve.width??2.15,
      'stroke-dasharray':curve.dash,'stroke-linecap':curve.cap??'butt','stroke-linejoin':'round'};
  }

  function boundSample(parent,x,y,curve,points=curve.onlySamples){
    if(points){
      svg(parent,'rect',{x:x+boundSampleWidth/2-4,y:y-4,width:8,height:8,fill:'none',
        stroke:curve.color,'stroke-width':1.7});
    }else{
      svg(parent,'line',{x1:x+1,y1:y,x2:x+boundSampleWidth-1,y2:y,...boundStroke(curve)});
    }
  }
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
  const describe = (e,k='k') => e.lower===e.upper ? k+' = '+e.lower : e.lower+' ≤ '+k+' ≤ '+e.upper;
  const maximumTex=String.raw`k_{\max}`;
  function boundsTex(e){
    return e.lower===e.upper
      ? maximumTex+'='+e.lower
      : e.lower+String.raw`\le `+maximumTex+String.raw`\le `+e.upper;
  }

  function math(parent,tex,fallback){
    const formula=document.createElement('span');
    formula.className='acp-math';
    formula.textContent=fallback;
    window.katex?.render(tex,formula,{throwOnError:false});
    parent.append(formula);
  }

  // Native SVG text keeps the exported math selectable and independent of web fonts.
  function svgMath(node,text){
    node.replaceChildren();
    for(const part of text.split(/\b(k_max|[ntk])\b/)){
      if(part==='k_max'){
        svg(node,'tspan',{'font-family':'Georgia, serif','font-style':'italic'},'k');
        svg(node,'tspan',{'font-family':'Georgia, serif','font-size':'72%','baseline-shift':'sub'},'max');
      }else if(/^[ntk]$/.test(part)){
        svg(node,'tspan',{'font-family':'Georgia, serif','font-style':'italic'},part);
      }else if(part)node.append(part);
    }
    return node;
  }

  const ticks = (min,max,target) => {
    const gap = Math.max(1,(max-min)/target), base = 10**Math.floor(Math.log10(gap));
    const step = [1,2,3,5,10].find(d=>d*base>=gap)*base;
    const values=[];
    for(let i=Math.ceil(min/step)*step;i<=max;i+=step)values.push(i);
    if(!values.length)values.push(min);
    return values;
  };

  const paper='#fffefb', rule='#dce4ef', axis='#7a8aa3', selected='#18366d';
  const clamp=(v,min,max)=>Math.max(min,Math.min(v,max));
  const coords=pts=>pts.map(p=>p.x+','+p.y).join(' ');
  function caption(node){
    attr(node,'font-family','Georgia, serif');
    attr(node,'font-weight','600');
    return node;
  }
  const axisTitle={k:'AC subspace dimension',n:'Qubit number',t:'AC order'};
  function axisLabel(parent,key,x,y,size,short=false){
    const text=label(parent,x,y,short?'':axisTitle[key]+' ','middle',size,ink);
    attr(text,'data-axis',key);
    attr(text,'font-weight','600');
    svg(text,'tspan',{'font-family':'Georgia, serif','font-style':'italic','font-size':size+2,fill:blue},key);
    if(key==='k')attr(text,'transform','rotate(-90 '+x+' '+y+')');
    return text;
  }

  // Keep the entire dimension label in the margin, even when the camera
  // is tilted almost straight down and the projected axis is very short.
  function dimensionAxis(parent,small,mid,height){
    const size=small?14:16, x=small?14:18;
    const half=size*6.7;
    const y=clamp(mid,half+34,height-half-12);
    axisLabel(parent,'k',x,y,size);
    return [0,y-half,x+6,y+half];
  }

  function tickValues(peak,limit){
    const values=ticks(0,peak,Math.max(1,Math.floor(limit)));
    if(values.at(-1)!==peak){
      if(values.length>1 && peak-values.at(-1)<peak/limit*.6)values.pop();
      values.push(peak);
    }
    return values;
  }

  function hatch(graph){
    const defs=svg(graph,'defs',{});
    const pattern=svg(defs,'pattern',{id:'acp-range-lines',width:7,height:7,patternUnits:'userSpaceOnUse'});
    svg(pattern,'path',{d:'M-1 1L1 -1 M0 7L7 0 M6 8L8 6',fill:'none',stroke:'#9a84bd','stroke-width':1});
  }

  function cross(parent,x,y,r,color,width,attributes={}){
    svg(parent,'path',{...attributes,d:'M'+(x-r)+' '+(y-r)+'l'+2*r+' '+2*r+'m-'+2*r+' 0l'+2*r+' -'+2*r,
      stroke:color,'stroke-width':width,fill:'none','stroke-linecap':'round'});
  }

  function maximumDot(parent,x,y,radius,attributes={}){
    svg(parent,'circle',{cx:x,cy:y,r:radius,fill:selected,stroke:paper,
      'stroke-width':Math.min(1.35,radius*.46),'pointer-events':'none',...attributes});
  }

  function legendIcon(parent,x,y,kind){
    if(kind==='exact'){
      maximumDot(parent,x,y,4.5);
      return;
    }
    if(kind==='zero'){
      cross(parent,x,y,4.5,grey,1.8);
      return;
    }
    const bar={x:x-6,y:y-6,width:12,height:12};
    svg(parent,'rect',{...bar,fill:kind==='range'?rangeFill:barFill,stroke:kind==='range'?'none':barBlue,rx:1});
    if(kind==='range'){
      svg(parent,'path',{d:'M'+(x-6)+' '+(y-1)+'l5 -5m-5 11l11 -11m-5 12l6 -6',fill:'none',stroke:'#9a84bd','stroke-width':1.1});
    }
    line(parent,{x:x-7,y:y-6},{x:x+7,y:y-6},kind==='range'?purple:blue,1.6);
  }

  function barTop(parent,x,top,width,height,style){
    const r=Math.min(2.4,width*.19,height/2);
    svg(parent,'path',{d:'M'+x+' '+(top+height)+'V'+(top+r)+'q0 -'+r+' '+r+' -'+r+
      'h'+(width-2*r)+'q'+r+' 0 '+r+' '+r+'v'+(height-r)+'Z',...style});
  }

  function roofColor(value,peak){
    return 'hsl(220,57%,'+(87-51*Math.sqrt(value/peak))+'%)';
  }

  function roofScale(parent,x,y,width,peak){
    for(let value=1;value<=peak;value++){
      svg(parent,'rect',{x:x+(value-1)*width/peak,y,width:width/peak+.05,height:8,fill:roofColor(value,peak)});
    }
    const marks=new Set(peak<6?[1,peak]:[1,Math.round(peak/2),peak]);
    for(const k of marks){
      const center=x+(k-.5)*width/peak;
      label(parent,center,y+20,k,'middle',11,ink);
    }
  }

  // The same footprint defines both prisms and the tiles seen from above.
  function cellCorners(p,{u,v}){
    return [[-1,1],[-1,-1],[1,-1],[1,1]].map(([i,j])=>({x:p.x+i*u.x+j*v.x,y:p.y+i*u.y+j*v.y}));
  }

  function prism(group,base,top,face,colors,uncertain,{roof=true,plan=false}={}){
    const lower=cellCorners(base,face),upper=cellCorners(top,face);
    for(let i=0;i<2&&!plan;i++){
      const points=coords([lower[i],lower[i+1],upper[i+1],upper[i]]);
      svg(group,'polygon',{points,fill:colors[i],stroke:colors[i],'stroke-width':.35});
      if(uncertain)svg(group,'polygon',{points,fill:'url(#acp-range-lines)','pointer-events':'none'});
    }
    if(!roof)return;
    const points=coords(upper);
    svg(group,'polygon',{points,fill:colors[2],stroke:paper,'stroke-opacity':.85,'stroke-width':.62,'data-roof':''});
    if(uncertain)svg(group,'polygon',{points,fill:'url(#acp-range-lines)','pointer-events':'none'});
  }

  function drawBar(parent,record,width,face,current,spacing,plan,peak,markers){
    const {e,base,lo,hi}=record;
    const space=!!face, context=space&&current.t!==e.t;
    const focus=e===current, open=e.lower<e.upper;
    const g=svg(parent,'g',{'data-pair':key(e),'aria-label':'n = '+e.n+', t = '+e.t+', '+describe(e)});
    const half=width/2;
    const zero=clamp(spacing*.27,1.1,space?4.5:5);
    if(focus&&!space){
      const margin=clamp(spacing*.1,1.3,3.5);
      const xRadius=(e.upper===0?zero:half)+margin, yRadius=(e.upper===0?zero:0)+margin;
      svg(g,'rect',{x:hi.x-xRadius,y:hi.y-yRadius,width:2*xRadius,height:base.y-hi.y+2*yRadius,
        rx:Math.min(xRadius,4),fill:paper,'fill-opacity':.85,stroke:selected,'stroke-width':1.6,'pointer-events':'none'});
    }
    if(!e.upper){
      if(plan)prism(g,base,base,face,['','','#e4e9f1'],false,{plan});
      cross(g,base.x,base.y,zero,focus?selected:grey,clamp(spacing*.16,.9,space?1.5:1.9),{'data-bar':'zero'});
    }
    const segment=(from,to,kind)=>{
      const part=svg(g,'g',{'data-bar':kind});
      const uncertain=kind==='range';
      if(space){
        const exactTop=plan?roofColor(e.upper,peak):context?'#80a3df':'#6696eb';
        const blues=focus?['#214e9d','#17386f',plan?exactTop:'#7cafff']:
          context?['#6087c5','#466eae',exactTop]:['#3975cc','#2556a5',exactTop];
        const intervals=context?['#e3dbf2','#c9b8e4','#ddd0f4']:['#e9dff9','#c7b6e6','#e8dafa'];
        prism(part,from,to,face,uncertain?intervals:blues,uncertain,{roof:uncertain||!open,plan});
      }else{
        const x=from.x-half,height=from.y-to.y;
        if(uncertain){
          barTop(part,x,to.y,width,height,{fill:rangeFill});
          barTop(part,x,to.y,width,height,{fill:'url(#acp-range-lines)'});
          line(part,{x:x+.6,y:to.y},{x:x+width-.6,y:to.y},purple,clamp(width*.16,.8,1.8));
        }else{
          barTop(part,x,to.y,width,height,{
            fill:focus?selectedBarFill:barFill,stroke:focus?selectedBarBlue:barBlue,
            'stroke-width':clamp(width*.12,.45,1.25),'stroke-linejoin':'round',
          });
        }
      }
    };
    if(e.lower>0)segment(base,lo,'lower');
    if(open)segment(lo,hi,'range');
    if(space&&focus){
      const top=coords(cellCorners(hi,face));
      svg(g,'polygon',{points:top,fill:'none',stroke:paper,'stroke-width':2.8,'pointer-events':'none'});
      svg(g,'polygon',{points:top,fill:'none',stroke:selected,'stroke-width':1.5,'pointer-events':'none'});
    }
    if(!open&&e.upper>0){
      const radius=space?clamp(spacing*.27,1.05,3.3):clamp(spacing*.24,1.4,4);
      maximumDot(space?g:markers,hi.x,hi.y,radius,{'data-optimum':key(e)});
    }
    if(space){
      if(!e.upper)svg(g,'polygon',{points:coords(cellCorners(base,face)),fill:'transparent','data-hit':''});
    }else{
      const hit=Math.max(half,Math.min(spacing*.48,18));
      svg(g,'rect',{x:hi.x-hit,y:hi.y-5,width:2*hit,height:base.y-hi.y+10,fill:'transparent','data-hit':''});
    }
  }

  function planAxes(graph,w,h,[n0,n1,t0,t1],current){
    const small=w<500, size=small?12:14;
    const left=small?51:62, right=w-(small?14:22), top=55, bottom=h-56;
    const frame=svg(graph,'g',{'pointer-events':'none'});
    const spacing=(right-left)/(n1-n0+1), row=(bottom-top)/(t1-t0+1);
    const project=e=>({x:left+(e.n-n0+.5)*spacing,y:top+(e.t-t0+.5)*row,z:0});
    svg(frame,'rect',{x:left,y:top,width:right-left,height:bottom-top,fill:'#f7f9fc',stroke:rule});
    const y=project(current).y;
    svg(frame,'rect',{x:left,y:y-row/2,width:right-left,height:row,fill:selection});
    const tick=(x,y,value,anchor,focus)=>{
      const text=label(frame,x,y,value,anchor,size,focus?blue:ink);
      if(focus)attr(text,'font-weight',700);
    };
    const seen=[];
    for(const n of new Set([current.n,n0,n1,...ticks(n0,n1,(right-left)/40)])){
      const {x}=project({n,t:t0});
      if(seen.some(v=>Math.abs(v-x)<31))continue;
      tick(x,bottom+23,n,'middle',n===current.n);
      seen.push(x);
    }
    for(let t=t0;t<=t1;t++)tick(left-9,project({n:n0,t}).y+size*.35,t,'end',t===current.t);
    axisLabel(frame,'n',(left+right)/2,h-7,small?14:16);
    const order=axisLabel(frame,'t',small?13:18,(top+bottom)/2,small?14:16);
    attr(order,'transform','rotate(-90 '+order.getAttribute('x')+' '+order.getAttribute('y')+')');
    return {project,spacing,width:spacing,face:{u:{x:spacing/2,y:0},v:{x:0,y:row/2}}};
  }

  // Project the axis ticks and labels with the same camera as the bars.
  function axes3D(graph,w,h,peak,limits,tilt,angle,current){
    const small=w<560, size=small?12:14;
    const [n0,n1,t0,t1]=limits;
    const radians=Math.PI/180, c=Math.cos(angle*radians),s=Math.sin(angle*radians);
    const pitch=tilt*radians;
    const dx=Math.abs(c)+.74*Math.abs(s);
    const dz=Math.abs(s)+.74*Math.abs(c);
    const left=small?62:69,right=small?51:58;
    const horizontal=(w-left-right)/dx;
    const back=dz*Math.sin(pitch), up=.68*Math.cos(pitch);
    const top=small?54:64, bottom=h-(small?57:68);
    const unit=(bottom-top)/(back+up);
    const project=(e,k=0)=>{
      const x=(e.n-n0+.5)/(n1-n0+1)-.5,z=.74*((t1-e.t+.5)/(t1-t0+1)-.5);
      const depth=s*x+c*z;
      return {x:(left+w-right)/2+(x*c-z*s)*horizontal,y:bottom-unit*((depth+dz/2)*Math.sin(pitch)+up*k/peak),z:depth};
    };
    const at=(n,t,k=0)=>project({n,t},k);
    const [nearN,farN]=s>0?[n0,n1]:[n1,n0];
    const [nearT,farT]=c>0?[t1,t0]:[t0,t1];
    const outerN=n=>n===n0?n-.5:n+.5;
    const outerT=t=>t===t0?t-.5:t+.5;
    const origin=at(outerN(nearN),outerT(nearT));
    const endN=at(outerN(farN),outerT(nearT));
    const endT=at(outerN(nearN),outerT(farT));
    const far=at(outerN(farN),outerT(farT));
    const side=endN.x<endT.x?endN:endT;
    const frame=svg(graph,'g',{'pointer-events':'none'});
    const polygon=(points,fill)=>svg(frame,'polygon',{points:coords(points),fill,stroke:'#cdd8e9','stroke-width':1});
    const rise=unit*up;
    const lift=(p,k=peak)=>({...p,y:p.y-rise*k/peak});
    polygon([endN,far,lift(far),lift(endN)],'#fafbfd');
    polygon([endT,far,lift(far),lift(endT)],'#f5f8fc');
    polygon([origin,endN,far,endT],'#eff3f9');
    const low=current.t-.5, high=current.t+.5;
    svg(frame,'polygon',{points:coords([at(n0-.5,low),at(n1+.5,low),at(n1+.5,high),at(n0-.5,high)]),fill:'#cfddf7','fill-opacity':.8});
    const used=[];
    const put=(p,name,anchor='middle',em=false)=>{
      const fontSize=em?size+1:size;
      const width=String(name).length*fontSize*.59+4;
      const start=p.x-(anchor==='middle'?width/2:anchor==='end'?width:0);
      const box=[start,p.y-fontSize/2-2,start+width,p.y+fontSize/2+2];
      if(box[0]<0 || box[2]>w || box[1]<28 || box[3]>h || used.some(b=>!(box[2]<b[0]||box[0]>b[2]||box[1]>b[3]||box[3]<b[1])))return false;
      used.push(box);
      const text=label(frame,p.x,p.y+fontSize*.34,name,anchor,fontSize,em?blue:ink);
      if(em)attr(text,'font-weight',600);
      return true;
    };
    const kTop=lift(side);
    used.push(dimensionAxis(frame,small,(side.y+kTop.y)/2,h));
    line(frame,side,kTop,axis,1.5);
    // Keep floor labels parallel to the visible edges and outside the tick labels.
    const edgeLabel=(end,key)=>{
      const x=(origin.x+end.x)/2, y=(origin.y+end.y)/2;
      const slope=Math.atan((end.y-origin.y)/(end.x-origin.x || .001));
      const offset=small?43:48;
      const length=Math.hypot(end.x-origin.x,end.y-origin.y);
      const fontSize=small?14:16;
      const short=length<(key==='n'?155:115);
      const half=short?9:key==='n'?fontSize*4.05:fontSize*3;
      const vx=Math.abs(Math.cos(slope)),vy=Math.abs(Math.sin(slope));
      const dx=half*vx+12*vy,dy=half*vy+12*vx;
      const xx=clamp(x-offset*Math.sin(slope),small?24+dx:31+dx,w-dx-2);
      const yy=clamp(y+offset*Math.cos(slope),36+dy,h-dy-2);
      const text=axisLabel(frame,key,xx,yy+fontSize*.33,fontSize,short);
      attr(text,'transform','rotate('+(slope/radians)+' '+xx+' '+yy+')');
      // Reserve a narrow strip along the text, leaving the adjacent ticks visible.
      const steps=Math.ceil(half/4);
      for(let j=-steps;j<=steps;j++){
        const px=xx+half*j/steps*Math.cos(slope),py=yy+half*j/steps*Math.sin(slope);
        used.push([px-11,py-11,px+11,py+11]);
      }
    };
    for(const v of tickValues(peak,rise/32)){
      if(v>0&&v<peak){
        line(frame,lift(endN,v),lift(far,v),rule);
        line(frame,lift(endT,v),lift(far,v),rule);
      }
      const q=lift(side,v);
      line(frame,{x:q.x-5,y:q.y},q,axis,1.3);
      put({x:q.x-9,y:q.y},v,'end');
    }
    edgeLabel(endN,'n');
    edgeLabel(endT,'t');
    const edgeTicks=(end,start,finish,from,to,projectAt,special)=>{
      const distance=Math.hypot(end.x-origin.x,end.y-origin.y);
      const ox=(origin.y-end.y)/distance*(end.x<origin.x?-1:1);
      const oy=Math.abs(end.x-origin.x)/distance;
      const steep=oy<.68;
      const target=Math.max(2,Math.floor(distance/(steep?27:51)));
      const values=new Set([special,finish,start,...ticks(from,to,target)]);
      for(const v of values){
        const [p,q]=projectAt(v);
        const focus=v===special;
        if(v!==start&&v!==finish||focus)line(frame,p,q,focus?'#89a4cd':rule,focus?1.5:1);
        const advance=v===start?Math.min(distance*.15,17):0;
        const x=p.x+ox*(small?15:19)+advance*(end.x-origin.x)/distance;
        const y=p.y+oy*(small?16:20)-advance*(origin.y-end.y)/distance;
        if(put({x,y},v,'middle',focus)){
          line(frame,p,{x:p.x+ox*6,y:p.y+oy*6},focus?blue:axis,focus?1.5:1);
        }
      }
      line(frame,origin,end,axis,1.15);
    };
    edgeTicks(endN,nearN,farN,n0,n1,n=>[at(n,outerT(nearT)),at(n,outerT(farT))],current.n);
    edgeTicks(endT,nearT,farT,t0,t1,t=>[at(outerN(nearN),t),at(outerN(farN),t)],current.t);
    const depth=unit*Math.sin(pitch);
    const spacing=Math.hypot(horizontal*c,depth*s)/(n1-n0+1);
    // A bar covers one integer cell in n and t, so neighboring roofs meet.
    const halfQubit=.5/(n1-n0+1), halfOrder=.37/(t1-t0+1);
    const u={x:horizontal*c*halfQubit*(s<0?-1:1),y:-depth*Math.abs(s)*halfQubit};
    const v={x:-horizontal*s*halfOrder*(c<0?-1:1),y:-depth*Math.abs(c)*halfOrder};
    const width=2*(Math.abs(u.x)+Math.abs(v.x));
    return {project,spacing,width,face:{u,v,height:-u.y-v.y},used};
  }

  // Position the selected value in free space, clear of axis text and data marks.
  function annotate(graph,w,h,records,current,space,used,active,project,widthBar){
    const focus=records.find(record=>record.e===current);
    const formula=describe(current,'k_max');
    const text=space?'n = '+current.n+' · t = '+current.t+' · '+formula:formula;
    const font=w<500?12:14;
    const g=svg(graph,'g',{'pointer-events':'none','data-annotation':'selection'});
    const caption=svgMath(label(g,0,0,'','middle',font,'white'),text);
    attr(caption,'font-weight','600');
    const width=Math.ceil(text.length*font*.49)+20, height=font+13;
    const padding=widthBar/2+5;
    const occupied=records.map(({base,hi})=>[base.x-padding,hi.y-7,base.x+padding,base.y+7]);
    for(const c of active){
      for(const {e,k} of c.points){
        if(k===null)continue;
        const p=project(e,k);
        occupied.push([p.x-4,p.y-4,p.x+4,p.y+4]);
      }
    }
    const intersects=(x,y,b)=>x-width/2<b[2]&&x+width/2>b[0]&&y-height/2<b[3]&&y+height/2>b[1];
    let best=null,score=Infinity;
    const start=focus.hi;
    const offsets=space?[40,68,100,136,182,242,300,370]:[36,62,90,116];
    for(const distance of offsets){
      for(const shift of [0,1,-1,.5,-.5,1.5,-1.5]){
        const x=clamp(start.x+shift*(width/2+distance*.78),width/2+(space?5:w<500?56:73),w-4-width/2);
        for(const sign of [-1,1]){
          const y=start.y+distance*sign;
          if(y<34+height/2||y>h-54-height/2||used.some(b=>intersects(x,y,b)))continue;
          let cost=Math.hypot(start.x-x,start.y-y)+(sign>0?6:0);
          if(cost>=score)continue;
          for(const box of occupied)if(intersects(x,y,box))cost+=500;
          if(cost<score){score=cost;best={x,y};}
        }
      }
    }
    if(!best||score>=500){g.remove();return;}
    const {x,y}=best;
    const edge={x:clamp(start.x,x-width/2+9,x+width/2-9),y:y+Math.sign(start.y-y)*height/2};
    const len=Math.hypot(edge.x-start.x,edge.y-start.y);
    const point={x:start.x+10*(edge.x-start.x)/len,y:start.y+10*(edge.y-start.y)/len};
    line(g,point,edge,paper,3.8,{'stroke-opacity':.88});
    line(g,point,edge,selected,1.4);
    svg(g,'rect',{x:x-width/2,y:y-height/2,width,height,rx:5,fill:selected,stroke:paper,'stroke-width':1});
    attr(caption,'x',x);
    attr(caption,'y',y+font*.35);
    g.append(caption);
  }

  function axes2D(graph,w,h,peak,a,b,mode,current){
    const small=w<500, size=small?13:14;
    const left=small?49:66,right=w-(small?14:24),bottom=h-(small?59:64),top=small?57:64;
    const spacing=(right-left)/(b-a+1);
    const x=i=>left+(i-a+.5)*spacing;
    const y=k=>bottom-(bottom-top)*k/peak;
    const width=Math.min(spacing*.72,46);
    const cx=x(current[mode]),bw=clamp(spacing*.94,6,62);
    const frame=svg(graph,'g',{'pointer-events':'none'});
    const used=[dimensionAxis(frame,small,(top+bottom)/2,h)];
    svg(frame,'rect',{x:cx-bw/2,y:top-10,width:bw,height:bottom-top+16,fill:selection,rx:4});
    const levels=new Set([current.lower,current.upper]);
    const values=tickValues(peak,(bottom-top)/32);
    // Mark selected heights directly on the scale when space permits.
    for(const v of levels){
      if(values.every(i=>Math.abs(y(v)-y(i))>=size+6))values.push(v);
    }
    for(const v of values){
      const p=y(v),focus=levels.has(v);
      const color=v===current.lower?blue:purple;
      line(frame,{x:left,y:p},{x:right,y:p},v===0?axis:rule,v===0?1.4:1);
      if(focus && v>0)line(frame,{x:left,y:p},{x:cx,y:p},color,1.2,{'stroke-dasharray':'4 4','stroke-opacity':.6});
      line(frame,{x:left-5,y:p},{x:left,y:p},focus?color:axis,focus?2:1.3);
      const tick=label(frame,left-10,p+size*.35,v,'end',size,focus?color:ink);
      if(focus)attr(tick,'font-weight',700);
    }
    line(frame,{x:left,y:top-5},{x:left,y:bottom},axis,1.4);
    // Keep ticks at a regular interval, reserving room for both ends and the selected value.
    const labels=[], minGap=small?24:29;
    const showTick=i=>{
      const center=x(i);
      if(labels.some(u=>Math.abs(center-u)<minGap))return;
      labels.push(center);
      const isCurrent=i===current[mode];
      const txt=label(frame,center,bottom+26,i,'middle',isCurrent?size+1:size,isCurrent?blue:ink);
      if(isCurrent)attr(txt,'font-weight',700);
    };
    for(const i of [current[mode],a,b,...ticks(a,b,Math.max(2,(right-left)/minGap))])showTick(i);
    for(let i=a;i<=b;i++){
      const major=labels.includes(x(i));
      if(!major && spacing<7)continue;
      line(frame,{x:x(i),y:bottom+6},{x:x(i),y:bottom+(major?12:9)},i===current[mode]?blue:major?axis:'#bdcadc',major?1.3:1);
    }
    axisLabel(frame,mode,(left+right)/2,h-7,small?14:16);
    line(frame,{x:cx,y:top-6},{x:cx,y:bottom},'#89a4cd',1.4,{'stroke-dasharray':'3 4'});
    return {project:(e,k)=>({x:x(e[mode]),y:y(k),z:0}),spacing,width,used};
  }
  const lower=window.ACBounds?.lowerSeries;

  function init(data,onSelect){
    const panel=document.getElementById('dimension-plots');
    if(!panel || !window.ACBounds)return;
    const $=id=>document.getElementById('acp-'+id);
    const legend=panel.querySelector('.acp-legend');
    const curveLegend=document.createElement('div');
    curveLegend.className='acp-curve-legend';
    const keyRows=[];
    for(const [kind,name,meaning] of evidence){
      const row=document.createElement('div');
      row.className='acp-key';
      legendIcon(svg(row,'svg',{width:20,height:20,'aria-hidden':'true'}),10,10,kind);
      const description=document.createElement('div');
      const heading=document.createElement('strong');
      heading.textContent=name;
      const explanation=document.createElement('div');
      explanation.textContent=meaning;
      description.append(heading,explanation);
      row.append(description);
      legend.append(row);
      keyRows.push([heading,explanation]);
    }
    const scale=document.createElement('div');
    scale.className='acp-roof-scale';
    scale.hidden=true;
    scale.append('Exact maximum ');
    math(scale,maximumTex,'k max');
    legend.after(scale,curveLegend);
    const example=$('example');
    const entries=new Map(data.entries.map(e=>[key(e),e]));
    const all=[{id:'best',label:'Best general upper bound',upper:window.ACBounds.best},
               ...lower, ...window.ACBounds.series];
    const curves=all.map(c=>({...c,...boundStyles[c.id],evaluate:c.lower||c.upper}));
    const checked=new Set(['best','construction']);
    const host=$('plot'),value=$('value'),angle=$('angle'),tilt=$('tilt'),fixed=$('fixed');
    const orderBar=$('orders'),range=$('range'),solo=$('solo'),scope=$('bounds-scope'),topView=$('top-view');
    const nsizes=data.numbers, orders=data.orders;
    const defaults=['best','construction','molien','packing','casimir','schmidt'];
    const extra=document.createElement('details');
    extra.innerHTML='<summary>More upper bounds</summary>';
    const more=document.createElement('div');
    $('curves').classList.add('acp-choices');
    more.className='acp-choices';
    extra.append(more);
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
      const sample=svg(option,'svg',{width:boundSampleWidth,height:12,'aria-hidden':'true'});
      boundSample(sample,0,6,c,false);
      const name=document.createElement('span');
      name.textContent=c.label+(c.lower?' (lower)':'');
      option.append(name);
      (defaults.includes(c.id)?$('curves'):more).append(option);
      controls.set(c.id,input);
    }
    $('curves').after(extra);
    $('clear').addEventListener('click',()=>{
      if(checked.size)checked.clear();
      else for(const id of ['best','construction'])checked.add(id);
      draw();
    });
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
    const orderLabel=document.createElement('span');
    orderBar.append(orderLabel);
    for(const t of orders){
      const button=document.createElement('button');
      button.type='button';button.textContent=t;button.dataset.order=t;
      attr(button,'aria-label','Order '+t);
      button.addEventListener('click',()=>selectClosest(inRange().filter(e=>e.t===t),'n'));
      orderBar.append(button);
    }
    const switchAxis=()=>{
      const space=isSpace();
      panel.toggleAttribute('data-space',space);
      for(const b of panel.querySelectorAll('[data-mode]'))attr(b,'aria-pressed',mode===b.dataset.mode);
      fixed.hidden=space;
      $('span').hidden=mode!=='n';
      panel.querySelector('.acp-orbit').hidden=panel.querySelector('.acp-camera').hidden=orderBar.hidden=!space;
      if(!space){
        fixed.querySelector('span').textContent=mode==='n'?'Order t':'Qubits n';
        value.replaceChildren(...(mode==='n'?orders:nsizes).map(i=>new Option(i,i)));
        value.value=mode==='n'?current.t:current.n;
      }
    };
    function sync(e){
      if(!e || current===e)return;
      current=e;
      if(current.n>Number(range.value))range.value='100';
      if(panel.open){switchAxis();draw();}
    }
    function choose(e,focus=false){
      if(e)onSelect(e,focus);
    }
    function selectClosest(list,variable){
      const diff=e=>Math.abs(e[variable]-current[variable]);
      const best=list.sort((a,b)=>diff(a)-diff(b)||Math.abs(a.t-current.t)-Math.abs(b.t-current.t))[0];
      if(best===current)draw();
      else choose(best);
    }
    for(const b of panel.querySelectorAll('[data-mode]'))b.addEventListener('click',()=>{
      mode=b.dataset.mode;switchAxis();draw();
    });
    value.addEventListener('change',()=>{
      const k=mode==='n'?'t':'n',v=Number(value.value);
      selectClosest(data.entries.filter(e=>e[k]===v),mode);
    });
    const inRange=()=>{
      const a=range.value==='near'?clamp(current.n-8,1,84):1;
      const b=range.value==='near'?a+16:Number(range.value);
      return data.entries.filter(e=>e.n>=a && e.n<=b);
    };
    range.addEventListener('change',()=>{
      const all=inRange(),row=all.filter(e=>e.t===current.t);
      selectClosest(row.length?row:all,'n');
    });
    for(const control of [solo,scope,$('full')])control.addEventListener('change',draw);
    const schedule=()=>{if(!frame)frame=requestAnimationFrame(()=>{frame=0;draw();});};
    for(const slider of [angle,tilt])slider.addEventListener('input',schedule);
    const isPlan=()=>isSpace()&&topView.getAttribute('aria-pressed')==='true';
    function setPlan(plan){
      attr(topView,'aria-pressed',plan);
      angle.disabled=tilt.disabled=plan;
      draw();
    }
    topView.addEventListener('click',()=>setPlan(!isPlan()));
    $('reset').addEventListener('click',()=>{
      angle.value=angle.defaultValue;
      tilt.value=tilt.defaultValue;
      setPlan(false);
    });
    panel.addEventListener('toggle',()=>{if(panel.open){switchAxis();draw();}});
    let lastWidth=0;
    if(window.ResizeObserver)new ResizeObserver(()=>{
      if(lastWidth!==host.clientWidth)schedule();
    }).observe(host);
    else window.addEventListener('resize',schedule);

    // General bounds have a fixed value at each integer pair through every camera move.
    const cache=new Map();
    function evaluate(curve,e){
      const id=curve.id+':'+key(e);
      if(!cache.has(id))cache.set(id,curve.evaluate(e.n,e.t));
      return cache.get(id);
    }
    function draw(){
      if(!panel.open || !current || host.clientWidth<1)return;
      lastWidth=host.clientWidth;
      const space=isSpace(),byN=mode==='n',plan=isPlan();
      panel.toggleAttribute('data-plan',plan);
      for(const [i,[heading,explanation]] of keyRows.entries()){
        const [,name,meaning]=(plan?planEvidence:evidence)[i];
        heading.textContent=name;
        explanation.textContent=meaning;
      }
      const w=Math.max(lastWidth,240),compact=w<540;
      const height3D=clamp(w*.70,compact?398:488,642);
      const h=space?(plan&&solo.checked?178:height3D):clamp(w*.57,336,461);
      const subset=space?inRange():data.entries;
      visible=subset.filter(e=>space?(!solo.checked||e.t===current.t):(byN?e.t===current.t:e.n===current.n));
      const last=byN?Math.max(...visible.map(e=>e.n)):Math.min(current.n,Math.max(...orders));
      const a=byN?current.t:1, b=byN?($('full').checked?100:Math.max(last,current.t+1)):last;
      $('scope').hidden=!space||solo.checked;
      const oneOrder=space&&(scope.value==='slice'||solo.checked);
      const rows=new Map();
      if(space){
        for(const e of visible){
          if(!rows.has(e.t))rows.set(e.t,[]);
          rows.get(e.t).push(e);
        }
        for(const row of rows.values())row.sort((a,b)=>a.n-b.n);
        orderLabel.textContent=w<=480?'t':'Order t';
        for(const button of orderBar.querySelectorAll('button')){
          const order=Number(button.dataset.order);
          attr(button,'aria-pressed',current.t===order);
          button.disabled=!subset.some(e=>e.t===order);
        }
        for(const slider of [angle,tilt])slider.nextElementSibling.value=slider.value.replace('-','−')+'°';
      }
      visible.sort((a,b)=>a.n-b.n || a.t-b.t);
      const domain=space?(oneOrder?rows.get(current.t):visible):
        Array.from({length:b-a+1},(_,i)=>byN?{n:a+i,t:current.t}:{n:current.n,t:a+i});
      const active=[];
      let peak=Math.max(1,...visible.map(e=>e.upper));
      for(const c of curves){
        const points=domain.map(e=>({e,k:evaluate(c,e)}));
        const available=points.some(p=>p.k!==null);
        const box=controls.get(c.id);
        box.disabled=!available;
        box.checked=available && checked.has(c.id);
        box.parentNode.toggleAttribute('data-off',!available);
        box.parentNode.title=available?'':'Does not apply in this view';
        if(available && checked.has(c.id)){
          active.push({...c,points});
          if(!plan)peak=Math.max(peak,...points.map(p=>p.k??0));
        }
      }
      $('clear').textContent=checked.size?'Clear':'Defaults';
      const fixedTitle=byN||space?'t = '+current.t:'n = '+current.n;
      const title=plan?'Maximum dimension · top view':space&&!solo.checked?
        (w<780?'Maximum dimension by n and t':'Maximum dimension by qubit number and AC order'):
        'Maximum dimension at '+fixedTitle;
      const summary=title+(plan
        ? '. Each tile represents an integer pair (n, t). Darker blue marks a larger exact maximum. Hatching marks open cases.'
        : '. The vertical axis shows the AC subspace dimension k. The solid section ends at the proved lower bound. The hatched section ends at the proved upper bound.')+
        ' Filled dots mark proved positive maxima. Crosses mark proved zeroes.';
      const graph=svg(document.createDocumentFragment(),'svg',{xmlns:ns,width:w,height:h,
        viewBox:'0 0 '+w+' '+h,tabindex:0,'font-family':'Arial, sans-serif',role:'group',
        'aria-label':summary+' Arrow keys select a record. Enter opens it.'});
      if(space)attr(graph,'data-space','true');
      if(plan)attr(graph,'data-plan','true');
      svg(graph,'title',{},title+' — Bar chart');
      svg(graph,'desc',{},summary);
      caption(svgMath(label(graph,3,23,'','start',w<320?15:compact?17:21,ink),title));
      const open=visible.filter(e=>e.lower!==e.upper).length;
      if(w>(space?555:490))label(graph,w-4,22,(visible.length-open)+' exact  ·  '+open+' open','end',14,'#49635c');
      const nValues=visible.map(e=>e.n),ts=visible.map(e=>e.t);
      const nMin=Math.min(...nValues),nMax=Math.max(...nValues);
      // In an inclined single-order slice, leave one row of space around the active row.
      const paddedSlice=space&&solo.checked&&!plan;
      const tMin=paddedSlice?Math.max(1,current.t-1):Math.min(...ts);
      const tMax=paddedSlice?Math.min(orders.at(-1),current.t+1):Math.max(...ts);
      const limits=[nMin,nMax,tMin,tMax];
      hatch(graph);
      const axes=plan?planAxes(graph,w,h,limits,current):space?
        axes3D(graph,w,h,peak,limits,+tilt.value,+angle.value,current):axes2D(graph,w,h,peak,a,b,mode,current);
      const {project,spacing,width,face,used=[]}=axes;
      const r=space?clamp(spacing*.4,compact?1.8:2.6,compact?3.7:4.7):clamp(spacing*.39,2.1,5.6);
      const overlays=svg(graph,'g',{'pointer-events':'none','data-bounds':space?(oneOrder?current.t:'all'):'2D'});
      // The thicker envelope goes underneath other bounds wherever they coincide.
      const layer=curve=>curve.id==='best'?0:curve.lower?2:1;
      const drawnCurves=plan?[]:[...active].sort((a,b)=>layer(a)-layer(b));
      for(const curve of drawnCurves){
        const {points,color}=curve;
        const path=[],singles=[];
        let last=null,continuing=false;
        for(let i=0;i<points.length;i++){
          const {e,k}=points[i];
          if(k===null){last=null;continuing=false;continue;}
          const p=project(e,k);
          if(space){
            // Short horizontal steps for the selected order. Do not span gaps.
            if(oneOrder){
              if(last && e.n===last.n+1){
                const mid=(last.n+e.n)/2,prev=project({n:mid,t:e.t},last.k),next=project({n:mid,t:e.t},k);
                if(!continuing)path.push('M'+coords([last]));
                path.push('L'+coords([prev,next,p]));
                continuing=true;
              }else{
                continuing=false;
                if(points[i+1]?.k==null||points[i+1].e.n!==e.n+1)singles.push(p);
              }
              last={...p,n:e.n,k};
            }else singles.push(p);
          }else{
            const end=points[i+1]?.k==null;
            if(last)path.push('H'+((p.x+last.x)/2)+' V'+p.y+' H'+(end?p.x+width/2:p.x));
            else if(end)singles.push(p);
            else path.push('M'+(p.x-width/2)+' '+p.y);
            last=p;
          }
        }
        curve.onlySamples=!path.length;
        if(path.length){
          const step={d:path.join(' '),fill:'none',...boundStroke(curve)};
          if(curve.lower)svg(overlays,'path',{...step,stroke:paper,'stroke-width':4.4});
          svg(overlays,'path',{...step,'data-bound':curve.id});
        }
        const radius=space&&!oneOrder?Math.min(3,r):Math.max(4,r+1.6);
        for(const p of singles){
          const box={x:p.x-radius,y:p.y-radius,width:2*radius,height:2*radius,fill:'none'};
          if(curve.lower)svg(overlays,'rect',{...box,stroke:paper,'stroke-width':3.2});
          svg(overlays,'rect',{...box,stroke:color,'stroke-width':1.6});
        }
      }
      // Preserve the depth order so a raised tile cannot cover a nearer neighbor.
      const records=visible.map(e=>({e,base:project(e,0),lo:project(e,e.lower),hi:project(e,e.upper)}));
      records.sort((a,b)=>b.base.z-a.base.z||Number(a.e===current)-Number(b.e===current));
      const markers=space?null:svg(document.createDocumentFragment(),'g',{'pointer-events':'none'});
      for(const record of records)drawBar(graph,record,width,face,current,spacing,plan,peak,markers);
      graph.append(overlays);
      if(!space){
        // Keep exact markers visible wherever they coincide with analytical curves.
        for(const cross of graph.querySelectorAll('[data-bar="zero"]'))graph.append(cross.parentNode);
        graph.append(markers);
      }
      if(!plan&&(!drag||!staleClick))annotate(graph,w,h,records,current,space,used,active,project,width);
      const focused=document.activeElement===drawing?.graph;
      delete tip.dataset.pairId;
      host.replaceChildren(graph);
      if(focused)graph.focus({preventScroll:true});
      drawing={graph,w,h,active,oneOrder,plan,peak};
      if(drag && staleClick)return;
      scale.hidden=!plan;
      scale.querySelector('svg')?.remove();
      if(plan){
        const scaleGraphic=svg(scale,'svg',{viewBox:'0 0 143 23',width:143,height:23,role:'img',
          'aria-label':'Exact maximum from 1 to '+peak});
        roofScale(scaleGraphic,4,0,135,peak);
      }
      curveLegend.replaceChildren();
      for(const c of (plan?[]:active)){
        const row=document.createElement('span');
        row.dataset.curve=c.id;
        const sample=svg(row,'svg',{width:boundSampleWidth,height:14,'aria-hidden':'true'});
        boundSample(sample,0,7,c);
        row.append(c.label+(c.lower?' (lower)':''));
        curveLegend.append(row);
      }
      const readout=$('readout');
      const result=document.createElement('strong');
      result.setAttribute('aria-label','n = '+current.n+'  ·  t = '+current.t+'  ·  '+describe(current,'k max'));
      math(result,'n='+current.n+String.raw`\quad t=`+current.t+String.raw`\quad `+boundsTex(current),
        'n = '+current.n+'  ·  t = '+current.t+'  ·  '+describe(current));
      readout.toggleAttribute('data-open',current.lower!==current.upper);
      const status=document.createElement('span');
      status.className='acp-status';
      status.textContent=current.lower===current.upper?'Exact maximum':'Proved bounds';
      const cap=document.createElement('span');
      const general=window.ACBounds.best(current.n,current.t);
      cap.append('General bound ');
      math(cap,maximumTex+String.raw`\le `+general,'k ≤ '+general);
      const record=document.createElement('button');
      record.type='button';record.textContent='View record ↓';
      record.addEventListener('click',()=>choose(current,true));
      readout.replaceChildren(status,result,cap);
      const ids=current.proofIds||[];
      const relevant=window.ACBounds.series.find(b=>b.upper(current.n,current.t)===current.upper && ids.includes(b.proofId));
      const proof=current.upper===0 && ids.includes('three-copy-pure')?'three-copy-pure':
        ids[0]!=='cross-condition' && current.lower===current.upper && current.upper>0 ? ids[0] :
        ids.find(p=>p.startsWith('pure-') && !current.upper) ||
        ids.find(p=>p==='phase-triangle' || (p==='molien-constructions' && current.t===3)) ||
        relevant?.proofId || ids.find(p=>p!=='cross-condition');
      const actions=document.createElement('div');
      actions.className='acp-record-actions';
      if(proof){
        const link=document.createElement('a');
        link.href='#proof-'+proof;link.textContent=current.lower===current.upper?'Proof ↘':'Bound proof ↘';
        link.title=data.proofs.find(p=>p.id===proof)?.title||'';
        actions.append(link);
      }
      actions.append(record);
      readout.append(actions);
      const openCase=current.lower<current.upper?current:visible.find(e=>e.t===current.t&&e.lower>0&&e.lower<e.upper)
        ||visible.find(e=>e.t===current.t&&e.lower<e.upper)||visible.find(e=>e.lower<e.upper);
      example.replaceChildren();
      example.hidden=!openCase;
      if(openCase){
        if(openCase!==current){
          const button=document.createElement('button');
          button.type='button';
          button.className='acp-example-link';
          button.append('Example ');
          math(button,'(n,t)=('+openCase.n+','+openCase.t+')','('+openCase.n+', '+openCase.t+')');
          button.addEventListener('click',()=>{
            choose(openCase);
            drawing.graph.focus({preventScroll:true});
          });
          example.append(button);
          math(example,boundsTex(openCase),describe(openCase));
        }
        const explanation=document.createElement('span');
        explanation.textContent=openCase.lower>0
          ? (plan?'Dimension '+openCase.lower+' is attained. The maximum is at most '+openCase.upper+'.':
            'Blue ends at '+openCase.lower+' (attained). Hatching ends at '+openCase.upper+' (upper bound).')
          : 'Existence is open. The maximum is at most '+openCase.upper+'.';
        example.append(explanation);
      }
      $('context').replaceChildren();
      if(plan)$('context').append('Blank cells have no record. Select a tile to see the dimension or its bounds.');
      else{
        $('context').append('Blank cells have no record.');
        if(space&&oneOrder&&active.length){
          $('context').append(' Curves shown for ');
          math($('context'),'t='+current.t,'t = '+current.t);
          $('context').append('.');
        }
      }
    }

    const tip=document.createElement('div');
    tip.className='acp-tip';
    attr(tip,'aria-hidden','true');
    const targetEntry=event=>entries.get(event.target.closest('[data-pair]')?.dataset.pair);
    function hover(event){
      const e=targetEntry(event);
      if(!e||!drawing||event.pointerType==='touch'){tip.remove();return;}
      if(tip.dataset.pairId!==key(e)){
        tip.dataset.pairId=key(e);
        const title=document.createElement('strong');
        math(title,'n='+e.n+String.raw`\quad t=`+e.t+String.raw`\quad `+boundsTex(e),'n = '+e.n+' · t = '+e.t+' · '+describe(e));
        tip.replaceChildren(title);
        if(!drawing.plan&&(!drawing.oneOrder||e.t===current.t)){
          for(const c of drawing.active){
            const k=evaluate(c,e);
            if(k===null)continue;
            const row=document.createElement('div');
            row.className='acp-tip-bound';
            row.append(c.label);
            math(row,maximumTex+(c.lower?'\\ge ':'\\le ')+k,'k '+(c.lower?'≥ ':'≤ ')+k);
            tip.append(row);
          }
        }
      }
      if(!tip.isConnected)host.append(tip);
      const bb=host.getBoundingClientRect(),x=event.clientX-bb.left,y=event.clientY-bb.top;
      tip.style.left=clamp(x+16+tip.offsetWidth>bb.width?x-16-tip.offsetWidth:x+16,0,bb.width-tip.offsetWidth)+'px';
      tip.style.top=clamp(y-14-tip.offsetHeight<0?y+18:y-14-tip.offsetHeight,0,bb.height-tip.offsetHeight)+'px';
    }
    host.addEventListener('pointerleave',()=>tip.remove());
    host.addEventListener('click',event=>{
      if(staleClick){staleClick=false;return;}
      const e=targetEntry(event);
      if(e && current!==e)choose(e);
    });
    host.addEventListener('keydown',event=>{
      if(event.altKey || event.ctrlKey || event.metaKey)return;
      const alongRow=isSpace()&&['ArrowLeft','ArrowRight'].includes(event.key);
      const list=alongRow?visible.filter(e=>e.t===current.t):visible;
      const i=list.indexOf(current);
      const index={ArrowLeft:i-1,ArrowRight:i+1,ArrowDown:i-1,ArrowUp:i+1,Home:0,End:list.length-1};
      if(event.key==='Enter'){event.preventDefault();choose(current,true);}
      else if(isSpace() && !solo.checked && ['ArrowDown','ArrowUp'].includes(event.key)){
        event.preventDefault();
        const available=[...new Set(list.map(e=>e.t))].sort((a,b)=>a-b);
        const next=available[available.indexOf(current.t)+(event.key==='ArrowDown'?-1:1)];
        if(next)selectClosest(list.filter(e=>e.t===next),'n');
      }else if(Object.hasOwn(index,event.key)){
        event.preventDefault();
        choose(list[clamp(index[event.key],0,list.length-1)]);
      }
    });
    host.addEventListener('pointerdown',event=>{
      staleClick=false;tip.remove();
      if(isSpace() && !isPlan() && event.isPrimary && event.button===0)
        drag={id:event.pointerId,x:event.clientX,y:event.clientY,angle:Number(angle.value),tilt:Number(tilt.value)};
    });
    host.addEventListener('pointermove',event=>{
      if(!drag){hover(event);return;}
      if(drag.id!==event.pointerId || !isSpace())return;
      const dx=event.clientX-drag.x,dy=event.clientY-drag.y;
      if(!staleClick && Math.hypot(dx,dy)<4)return;
      if(!staleClick)host.setPointerCapture(drag.id);
      staleClick=true;
      const next=Math.round(drag.angle+dx*270/host.clientWidth);
      angle.value=((next+180)%360+360)%360-180;
      tilt.value=Math.round(drag.tilt-dy*92/host.clientHeight);
      schedule();
    });
    for(const ev of ['pointerup','pointercancel','lostpointercapture'])window.addEventListener(ev,event=>{
      if(drag?.id===event.pointerId){drag=null;if(staleClick)schedule();}
    });

    $('save').addEventListener('click',()=>{
      if(!drawing)return;
      if(frame){cancelAnimationFrame(frame);frame=0;draw();}
      const {graph,w,h,active,oneOrder,plan,peak}=drawing;
      const exported=graph.cloneNode(true);
      for(const hit of exported.querySelectorAll('[data-hit]'))hit.remove();
      exported.removeAttribute('tabindex');
      exported.removeAttribute('data-space');
      exported.setAttribute('role','img');
      exported.setAttribute('aria-label',exported.querySelector('desc').textContent);
      const pad=17;
      const width=Math.max(w,295)+2*pad;
      let y=h+31,x=5;
      line(exported,{x:3,y:h+8},{x:w-3,y:h+8},rule);
      svgMath(label(exported,5,y,'','start',13,ink),
        'Selected    n = '+current.n+'    ·    t = '+current.t+'    ·    '+describe(current,'k_max'));
      y+=24;
      const legendEntries=plan?planEvidence:evidence;
      const columnWidth=w/legendEntries.length;
      const columns=columnWidth>=295;
      for(const [i,[kind,name,meaning]] of legendEntries.entries()){
        const offset=columns?i*columnWidth:0;
        legendIcon(exported,14+offset,y-4,kind);
        label(exported,30+offset,y,name,'start',13,ink);
        label(exported,30+offset,y+16,meaning,'start',11,grey);
        if(!columns||i===legendEntries.length-1)y+=37;
      }
      if(plan){
        svgMath(label(exported,5,y,'','start',12,ink),'Exact maximum k_max');
        roofScale(exported,135,y-9,135,peak);
        y+=20;
      }
      if(!plan){
        if(isSpace()&&active.length){
          svgMath(label(exported,5,y,'','start',12,ink),oneOrder?'Bounds at t = '+current.t:'Bounds at all visible orders');
          y+=24;
        }
        for(const c of active){
          const name=c.label+(c.lower?' (lower)':'');
          const length=boundSampleWidth+17+name.length*7;
          if(x>5&&x+length>width-2*pad){x=5;y+=21;}
          boundSample(exported,x,y-4,c);
          label(exported,x+boundSampleWidth+6,y,name,'start',13,ink);
          x+=length;
        }
      }
      const height=y+2*pad;
      attr(exported,'viewBox',[-pad,-pad,width,height].join(' '));
      attr(exported,'width',width);attr(exported,'height',height);
      exported.prepend(svg(document.createDocumentFragment(),'rect',{x:-pad,y:-pad,width,height,fill:'#fffdf7'}));
      const xml=new XMLSerializer().serializeToString(exported);
      const url=URL.createObjectURL(new Blob([xml],{type:'image/svg+xml;charset=utf-8'}));
      const a=document.createElement('a');
      a.href=url;
      a.download='AC-dimensions-'+(plan?'top':isSpace()?'3D':mode==='n'?'t'+current.t:'n'+current.n)+'.svg';
      document.body.append(a);a.click();a.remove();
      setTimeout(()=>URL.revokeObjectURL(url),30000);
    });
    return {sync};
  }
  window.DimensionPlots={init};
})();
