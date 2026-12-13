const assert = require("node:assert/strict");
const fs = require("node:fs"), path = require("node:path");

// Use the production renderer, importer and project store. Only the file picker is scripted.
module.exports = async function responsive({app,page,root,project,select,pick,projects}) {
  page.setDefaultTimeout(6500);
  const wait = () => page.waitForTimeout(420);
  // Playwright's CSS-sized screenshot clips the bottom at non-unit page zoom.
  const snapshot = name => app.evaluate(async ({BrowserWindow}, file)=>{
    const image=await BrowserWindow.getAllWindows()[0].webContents.capturePage();
    process.getBuiltinModule("fs").writeFileSync(file,image.toPNG());
  },path.join(root,name+".png"));
  const size = async (width,height,zoom) => {
    await app.evaluate(({BrowserWindow}, [width,height,zoom])=>{
      const win=BrowserWindow.getAllWindows()[0];
      win.setSize(width,height);
      win.webContents.setZoomFactor(zoom);
      return win.getBounds();
    },[width,height,zoom]);
    await wait();
    const actual=await app.evaluate(({BrowserWindow})=>BrowserWindow.getAllWindows()[0].getBounds());
    console.log("OUTER",width,height,zoom,JSON.stringify(actual));
    assert(Math.abs(actual.width-width)<=2 && Math.abs(actual.height-height)<=2, JSON.stringify(actual));
  };
  const first = await app.evaluate(({screen,BrowserWindow})=>({
    area: screen.getPrimaryDisplay().workArea,
    displays:screen.getAllDisplays().map(d=>[d.workArea,d.scaleFactor]),
    bounds:BrowserWindow.getAllWindows()[0].getBounds()
  }));
  console.log("START",JSON.stringify(first));
  const {area,bounds}=first;
  for(const [key,min,max] of [["width",900,1920],["height",580,1280]]){
    const expected=Math.min(area[key],Math.max(min,Math.min(max,Math.round(area[key]*.94))));
    assert(Math.abs(bounds[key]-expected)<=2,key+" "+bounds[key]+" vs "+expected);
  }
  const file=path.join(root,"31 rows.tsv");
  const rows=Array.from({length:31},(_,i)=>["Sample "+i,"Group "+i,i,100-i,100+i,12,20,21,17,i===17?1234.567891:19].join("\t"));
  fs.writeFileSync(file,["id\tlabel\tA\tB\tC\tD\tE\tF\tG\tH",...rows].join("\n")+"\n");
  await projects("create",{folderPath:await pick(project,"chooseDirectory")});
  const find = selector => page.locator(selector).first();
  const action = label => find('[aria-label="'+label+'"]');
  const open = async()=>{
    await page.reload();
    await page.waitForSelector(".workspace-sidebar",{state:"attached"});
    await wait();
    if(!await find(".import-view button").isVisible()) {
      await app.evaluate(({Menu})=>Menu.getApplicationMenu().getMenuItemById("analysis").click());
    }
    await select(file);
    await find(".import-view button").click();
    await page.waitForSelector(".data-table-wrap th");
    await wait();
    assert.equal(await page.locator(".data-table-wrap th").count(),10);
  };
  const footer=find(".table-pagination select");
  const width=selector=>find(selector).evaluate(node=>node.offsetWidth);
  const read=async tag=>{
    const v=await page.evaluate(()=>{
      const table=document.querySelector(".data-table-wrap"), box=table.getBoundingClientRect();
      const nav=document.querySelector(".table-pagination");
      const controls=[...nav.querySelectorAll("button,select,input")];
      const clear=controls.every(el=>{
        const r=el.getBoundingClientRect();
        return r.bottom<=innerHeight+1 && r.left>=0 && r.right<=innerWidth+1 &&
          el.contains(document.elementFromPoint(r.x+r.width/2,r.y+r.height/2));
      });
      const head=table.querySelector("th").getBoundingClientRect().bottom;
      const visible=[...table.querySelectorAll("tbody tr")].filter(row=>{
        const r=row.getBoundingClientRect();
        return r.top>=head-1 && r.bottom<=box.top+table.clientHeight+1;
      }).length;
      const overflow=Math.max(...[document.documentElement,nav,document.querySelector(".result-canvas")].map(el=>el.scrollWidth-el.clientWidth));
      return {viewport:[innerWidth,innerHeight],dpr:devicePixelRatio,visible,clear,overflow,
        scroll:table.scrollWidth-table.clientWidth,bar:table.offsetHeight-table.clientHeight-1,tableHeight:table.clientHeight};
    });
    console.log(tag,JSON.stringify(v));
    assert(v.clear && v.overflow<=1);
    return v;
  };
  try {
    await size(1220,740,1);
    await open();
    const side=".workspace-sidebar", pane="#parameter-pane";
    const top=await page.evaluate(()=>{
      const project=document.querySelector(".project-switcher");
      const button=project.getBoundingClientRect();
      const sidebar=project.closest(".workspace-sidebar").getBoundingClientRect();
      const title=document.querySelector(".product-titlebar").getBoundingClientRect();
      return {gap:button.top-sidebar.top, centerDelta:button.top+button.height/2-title.top-title.height/2,
        clickable:project.contains(document.elementFromPoint(button.left+button.width/2,button.top+button.height/2))};
    });
    console.log("PROJECT HEADER",JSON.stringify(top));
    await snapshot("project-top");
    assert(Math.abs(top.gap)<=1 && Math.abs(top.centerDelta)<=4 && top.clickable);
    const before=[await width(side),await width(pane)];
    await action("Resize sidebar").press("ArrowRight");
    await action("Resize parameters").press("ArrowLeft");
    await wait();
    const manual=[await width(side),await width(pane)];
    console.log("MANUAL",before,manual);
    assert.deepEqual(manual,before.map(n=>n+8));
    // The production importer intentionally samples 30 rows. macos-ui.cjs
    // also feeds all 31 rows directly to the renderer to cover the last page.
    assert.equal(await page.locator("tbody tr[aria-rowindex]").count(),30);
    await footer.selectOption("10");
    await find(".data-table-wrap").focus();
    for(const zoom of [1,1.25,1.5]){
      await size(900,580,zoom);
      const v=await read("ZOOM "+zoom);
      assert(v.visible>=6 && v.scroll<=0 && v.bar<=1);
      assert.equal(await width(pane),0);
      await snapshot("zoom-"+zoom);
      await action("Next page").click();
      assert.equal(await find(".page-range").textContent(),"11–20 of 30");
      await action("Previous page").click();
    }
    await action("Show Inspector").click();
    await wait();
    await read("FLOAT");
    await snapshot("floating");
    await page.keyboard.press("Escape");
    await wait();
    assert.equal(await width(pane),0);
    await action("Show Sidebar").click();
    await wait();
    await action("Show Inspector").click();
    await wait();
    assert((await read("BOTH")).visible>=6);
    await snapshot("both");
    await action("Next page").click();
    await footer.selectOption("25");
    assert.equal(await find(".page-range").textContent(),"1–25 of 30");
    await action("Hide Sidebar").click();
    await wait();
    const col=find("th [role=separator]");
    for(let i=0;i<18;i++)await col.press("ArrowRight");
    await wait();
    const column=await width("th");
    const long=await read("LONG");
    assert(long.scroll>0 && long.visible>=6);
    await size(1220,740,1);
    assert.deepEqual([await width(side),await width(pane)],manual);
    assert.equal(await width("th"),column);
    await action("Hide Inspector").click();
    await action("Hide Sidebar").click();
    await wait();
    await open();
    assert.equal(await footer.inputValue(),"25");
    assert.equal(await width("th"),column);
    assert.equal(await width(pane),0);
    await action("Show Sidebar").click();
    await action("Show Inspector").click();
    await wait();
    assert.deepEqual([await width(side),await width(pane)],manual);
    await find("th [role=separator]").press("Enter");
    await wait();
    assert((await width("th"))<column);
    const maximize=flag=>app.evaluate(({BrowserWindow},flag)=>{
      const win=BrowserWindow.getAllWindows()[0];
      if(flag)win.maximize();else win.unmaximize();
    },flag);
    await maximize(true); await wait(); await read("MAX");
    assert(await app.evaluate(({BrowserWindow})=>BrowserWindow.getAllWindows()[0].isMaximized()));
    await maximize(false); await wait(); await read("RESTORE");
    assert.deepEqual([await width(side),await width(pane)],manual);
    console.log("PASS preferences, reset, pagination, maximize and restore");
  } catch(e) {
    await snapshot("error");
    console.log("ERROR VIEW",(await page.locator("body").innerText()).slice(0,360));
    throw e;
  }
};
