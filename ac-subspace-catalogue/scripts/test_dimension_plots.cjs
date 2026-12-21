/* Smoke test of the offline plots. Run with Node and Playwright installed. */
'use strict';
const assert=require('node:assert/strict');
const path=require('node:path');
const fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const {chromium}=require('playwright');
(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROMIUM_EXECUTABLE});
  try{
    const page=await browser.newPage({viewport:{width:1360,height:950}});
    const errors=[];
    page.on('pageerror',e=>{errors.push(e.message);console.error(e.message);});
    const here=path.resolve(__dirname,'..');
    const data=JSON.parse(fs.readFileSync(path.join(here,'data/catalogue.json')));
    const panel=page.locator('#dimension-plots');
    const screenshot=async name=>{if(process.env.PLOT_SCREENSHOTS)await panel.screenshot({path:path.join(process.env.PLOT_SCREENSHOTS,name+'.png')});};
    const checkAxes=async(mode,plot=panel.locator('#acp-plot svg'))=>{
      const vertical=plot.locator('text[data-axis="k"]');
      assert.equal(await vertical.textContent(),'AC subspace dimension k');
      assert.ok(await vertical.isVisible(),mode+' dimension label is hidden');
      const fits=await vertical.evaluate(label=>{
        const box=label.getBoundingClientRect(),frame=label.ownerSVGElement.getBoundingClientRect();
        return box.height>box.width && box.left>=frame.left-1 && box.right<=frame.right+1 &&
          box.top>=frame.top-1 && box.bottom<=frame.bottom+1;
      });
      assert.ok(fits,mode+' dimension label must be vertical and entirely inside the SVG');
      if(mode!=='xyz')assert.equal(await plot.locator('text[data-axis="'+mode+'"]').textContent(),
        mode==='n'?'Qubit number n':'AC order t');
    };
    const downloadPlot=async mode=>{
      const [download]=await Promise.all([page.waitForEvent('download'),page.click('#acp-save')]);
      const file=fs.readFileSync(await download.path(),'utf8');
      // Check the saved figure independently of the catalogue's styles.
      const preview=await browser.newPage();
      try{
        await preview.setContent(file);
        await checkAxes(mode,preview.locator('svg'));
      }finally{await preview.close();}
      return file;
    };
    // Compare every segment with the catalogue, including open ranges starting at zero.
    const checkBars=async(filter,exported=null)=>{
      const entries=data.entries.filter(filter);
      const expected=entries.map(({n,t,lower,upper})=>{
        const parts=[];
        if(lower>0)parts.push('lower');
        if(upper>lower)parts.push('range');
        if(upper===0)parts.push('zero');
        return n+'-'+t+':'+parts.join(',');
      }).sort();
      const actual=await page.evaluate(text=>{
        const root=text===null?document.querySelector('#acp-plot svg'):new DOMParser().parseFromString(text,'image/svg+xml');
        const bars=[...root.querySelectorAll('g[data-pair]')].map(group=>{
          const parts=[...group.querySelectorAll('[data-bar]')].map(node=>node.getAttribute('data-bar')).sort();
          return group.getAttribute('data-pair')+':'+parts.join(',');
        }).sort();
        const dots=[...root.querySelectorAll('circle[data-optimum]')].map(dot=>dot.getAttribute('data-optimum')).sort();
        return {bars,dots};
      },exported);
      assert.deepEqual(actual.bars,expected);
      const exact=entries.filter(e=>e.upper>0&&e.lower===e.upper).map(e=>e.n+'-'+e.t).sort();
      assert.deepEqual(actual.dots,exact);
    };
    const checkMobileWidth=async()=>{
      const overflow=await panel.evaluate(root=>[root,...root.querySelectorAll('.acp-body,.acp-view,#acp-plot,.acp-legend,.acp-strip')]
        .filter(el=>el.scrollWidth>el.clientWidth+1).map(el=>el.id||el.className));
      assert.deepEqual(overflow,[]);
    };
    const check=async(n,t)=>{
      const readout=panel.locator('#acp-readout strong');
      const entry=data.entries.find(e=>e.n===n&&e.t===t);
      const expected=entry.lower===entry.upper?'k max = '+entry.lower:entry.lower+' ≤ k max ≤ '+entry.upper;
      assert.equal(await readout.getAttribute('aria-label'),'n = '+n+'  ·  t = '+t+'  ·  '+expected);
      assert.equal(await readout.locator('.katex').count(),1);
      assert.equal(await readout.locator('.katex-error').count(),0);
      assert.equal(await panel.locator('#acp-readout .acp-status').textContent(),entry.lower===entry.upper?'Exact maximum':'Proved bounds');
      assert.ok(page.url().includes('#n='+n+'&t='+t));
    };
    await page.goto(pathToFileURL(path.join(here,'index.html')).href+'#n=26&t=5');
    assert.equal(await panel.evaluate(el=>el.open),false);
    await panel.locator(':scope > summary').click();
    await page.waitForSelector('#acp-plot svg');
    const broken=await panel.locator('a[href^="#proof-"]').evaluateAll(anchors=>anchors.filter(a=>!document.getElementById(a.hash.slice(1))).map(a=>a.hash));
    assert.deepEqual(broken,[]);
    assert.equal(await panel.locator('.katex-error').count(),0);
    await check(26,5);
    await checkBars(e=>e.t===5);
    await checkAxes('n');
    await downloadPlot('n');
    assert.equal(await page.locator('#acp-readout a').getAttribute('href'),'#proof-four-copy-packing');
    await screenshot('graph');
    await page.locator('[data-pair="27-5"]').click();
    await check(27,5);
    await page.locator('#acp-plot svg').focus();
    await page.keyboard.press('ArrowLeft');
    await check(26,5);
    await page.keyboard.press('ArrowRight');
    await check(27,5);
    await page.check('#acp-full');
    await page.selectOption('#acp-value','2');
    await page.check('input[value="molien"]');
    await checkBars(e=>e.t===2);
    await screenshot('bounds');
    await page.click('[data-pair="31-2"]');
    await check(31,2);
    assert.equal(await page.locator('#acp-readout a').getAttribute('href'),'#proof-phase-triangle');
    assert.equal(await page.locator('#result-detail .katex-error').count(),0);
    assert.equal(await page.locator('#result-detail .basis-vector').count(),4);
    await page.click('[data-mode="t"]');
    await page.selectOption('#acp-value','25');
    await checkBars(e=>e.n===25);
    await checkAxes('t');
    await downloadPlot('t');
    await screenshot('byorder');
    await page.click('[data-pair="25-3"]');
    await check(25,3);
    await page.click('[data-mode="xyz"]');
    assert.equal(await panel.locator('[data-pair]').count(),data.entries.length);
    await checkBars(()=>true);
    await checkAxes('xyz');
    await screenshot('space');
    assert.match(await panel.locator('[data-annotation] text').textContent(),/n = 25 .*t = 3 .*kmax = 3/);
    await page.hover('[data-pair="25-3"] [data-roof]');
    assert.match(await panel.locator('.acp-tip').textContent(),/Best general upper bound/);
    const markers=panel.locator('[data-pair]');
    const countFor=async filter=>assert.equal(await markers.count(),data.entries.filter(filter).length);
    assert.equal(await panel.locator('[data-bounds]').getAttribute('data-bounds'),'3');
    await page.selectOption('#acp-bounds-scope','all');
    assert.equal(await panel.locator('[data-bounds]').getAttribute('data-bounds'),'all');
    await page.selectOption('#acp-bounds-scope','slice');
    await page.selectOption('#acp-range','26');
    await countFor(e=>e.n<=26);
    assert.equal(await panel.locator('[data-order="13"]').isDisabled(),true);
    await page.check('#acp-solo');
    await page.click('[data-order="4"]');
    await check(25,4);
    await countFor(e=>e.n<=26 && e.t===4);
    await checkBars(e=>e.n<=26 && e.t===4);
    await panel.locator('#acp-plot svg').focus();
    await page.keyboard.press('ArrowRight');
    await check(26,4);
    await page.uncheck('#acp-solo');
    await page.selectOption('#acp-range','near');
    await countFor(e=>e.n>=18 && e.n<=34);
    await page.click('#acp-clear');
    assert.equal(await panel.locator('[data-bounds] > *').count(),0);
    assert.equal(await panel.locator('.acp-curve-legend [data-curve]').count(),0);
    await page.click('#acp-clear');
    await page.selectOption('#acp-range','100');
    await page.click('[data-order="13"]');
    await check(96,13);
    await page.selectOption('#acp-range','26');
    await check(26,8);
    await page.selectOption('#acp-range','100');
    await page.click('[data-order="3"]');
    await page.locator('#acp-plot svg').focus();
    await page.keyboard.press('ArrowLeft');
    await check(25,3);
    const box=await page.locator('#acp-plot svg').boundingBox();
    await page.mouse.move(box.x+120,box.y+106);
    await page.mouse.down();
    await page.mouse.move(box.x+210,box.y+146,{steps:10});
    await page.mouse.up();
    assert.notEqual(await page.inputValue('#acp-angle'),'-18');
    assert.notEqual(await page.inputValue('#acp-tilt'),'44');
    await checkAxes('xyz');
    await page.click('#acp-reset');
    assert.equal(await page.inputValue('#acp-tilt'),'44');
    assert.equal(await page.inputValue('#acp-angle'),'-18');
    assert.equal(await panel.locator('.acp-curve-legend [data-curve="best"]').count(),1);
    const file=await downloadPlot('xyz');
    const exportedText=await page.evaluate(text=>new DOMParser().parseFromString(text,'image/svg+xml').documentElement.textContent,file);
    assert.ok(exportedText.includes('Bounds at t = 3') && file.includes('data-annotation="selection"'));
    assert.ok(file.includes('Best general upper bound')&&file.includes('Hatched extension')&&file.includes('Top gives the proved upper bound'));
    assert.equal(await page.evaluate(text=>new DOMParser().parseFromString(text,'image/svg+xml').querySelector('parsererror')?.textContent??'',file),'');
    await checkBars(()=>true,file);
    await page.click('#acp-top-view');
    assert.equal(await page.locator('#acp-top-view').getAttribute('aria-pressed'),'true');
    const plan=panel.locator('#acp-plot svg[data-plan]');
    assert.equal(await plan.count(),1);
    // Equal-height neighbors cover adjacent integer cells without a gap.
    const gap=await plan.evaluate(plot=>{
      const roof=(n,t)=>plot.querySelector('[data-pair="'+n+'-'+t+'"] [data-roof]').getBBox();
      const p=roof(24,3), q=roof(25,3), r=roof(24,2);
      return [q.x-p.x-p.width,p.y-r.y-r.height];
    });
    assert.ok(gap.every(value=>Math.abs(value)<1e-4));
    for (const t of [3,4]) {
      assert.equal(await plan.locator('circle[data-optimum="22-'+t+'"]').count(),1);
      assert.equal(await plan.locator('[data-pair="22-'+t+'"] [data-bar="range"]').count(),0);
    }
    assert.equal(await plan.locator('[data-pair="22-2"] [data-bar="range"] [data-roof]').count(),1);
    assert.equal(await plan.locator('[data-pair="27-3"]').count(),0);
    const [planDownload]=await Promise.all([page.waitForEvent('download'),page.click('#acp-save')]);
    const planFile=fs.readFileSync(await planDownload.path(),'utf8');
    assert.match(planFile,/Hatched roof/);
    assert.match(planFile,/Proved positive maximum/);
    await checkBars(()=>true);
    await checkBars(()=>true,planFile);
    await plan.locator('[data-pair="22-3"] [data-roof]').click();
    await check(22,3);
    await screenshot('plan');
    await page.click('#acp-top-view');
    await checkAxes('xyz');
    await page.setViewportSize({width:390,height:840});
    await screenshot('space-mobile');
    await checkMobileWidth();
    await checkAxes('xyz');
    await page.click('#acp-top-view');
    await checkMobileWidth();
    await page.click('#acp-reset');
    await checkAxes('xyz');
    await page.click('[data-mode="t"]');
    await screenshot('mobile');
    await checkMobileWidth();
    await checkAxes('t');
    await page.click('[data-mode="n"]');
    await checkMobileWidth();
    await checkAxes('n');
    await page.click('[data-mode="t"]');
    await page.locator('#acp-formulas summary').click();
    assert.equal(await panel.evaluate(el=>el.scrollWidth>el.clientWidth+1),false);
    await page.click('#acp-readout a');
    assert.equal(await page.evaluate(()=>document.querySelector(location.hash)?.open),true);
    assert.deepEqual(errors,[]);
    console.log('PASS: offline plot options, catalogue selection, all three views, keyboard, 3D rotation, standalone SVG, mobile layout and proof links.');
  }finally{await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
