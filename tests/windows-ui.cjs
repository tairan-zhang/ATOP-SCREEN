const { _electron } = require("playwright");
const assert = require("node:assert/strict");
const fs=require("node:fs"), path=require("node:path");
const [exe,root,input,mode="full",scale="1"]=process.argv.slice(2);
const profile=path.join(root,"隔离 用户");
const project=path.join(root,"项目 目录");
const exportsDir=path.join(root,"导出 目录");
for(const dir of [profile,project,exportsDir])fs.mkdirSync(dir,{recursive:true});
const env={...process.env};
for(const k of Object.keys(env))if(/^(ELECTRON_|ATOP_|PYTHON|CONDA|NODE_|R_|LC_|LANG$|Path$)/i.test(k))delete env[k];
env.PATH=env.SystemRoot+"\\System32;"+env.SystemRoot;
env.ATOP_RSCRIPT="should-not-be-used";
env.R_LIBS_USER="should-not-be-used";
env.PYTHONHOME="should-not-be-used";
async function run(){
 const app=await _electron.launch({executablePath:exe,args:["--user-data-dir="+profile,"--force-device-scale-factor="+scale,...(path.basename(exe)==="electron.exe"?[process.cwd()]:[])],env,timeout:60000});
 try {
  app.process().stderr.on("data",b=>process.stderr.write(b));
  const page=await app.firstWindow({timeout:30000});
  page.on("pageerror",e=>console.error("pageerror",e));
  await page.waitForFunction(()=>window.atop?.platform==="win32"&&document.body.innerText.length>10);
  const details=await app.evaluate(({app,Menu})=>({profile:app.getPath("userData"),version:app.getVersion(),resources:process.resourcesPath,menu:Menu.getApplicationMenu().items.map(m=>[m.label,m.submenu.items.map(i=>i.accelerator).filter(Boolean)])}));
  console.log("APP",exe,JSON.stringify(details),"PID",app.process().pid);
  assert.equal(details.version,require("../package.json").version);
  assert.equal(path.resolve(details.profile),profile);
  console.log("SCREEN",await page.evaluate(()=>[innerWidth,innerHeight,devicePixelRatio,document.body.innerText.slice(0,150)]));
  await page.screenshot({path:path.join(root,"window-"+scale+".png")});
  await app.evaluate(({dialog})=>{
   dialog.showOpenDialog=async()=>{const file=globalThis.nextTestSelection;globalThis.nextTestSelection=null;return {canceled:!file,filePaths:file?[file]:[]}};
  });
  const select=file=>app.evaluate((_,file)=>{globalThis.nextTestSelection=file},file);
  const call=(group,fn,...args)=>page.evaluate(([g,f,a])=>window.atop[g][f](...a),[group,fn,args]);
  const start=(command,values={})=>call("analysis","start",{command,...values});
  const projects=(f,...a)=>call("projects",f,...a);
  const pick=async(file,method="chooseInputFile")=>{await select(file);return call("files",method)};
  if(mode==="responsive")return await require("./windows-responsive.cjs")({app,page,root,project,select,pick,projects});
  const matrix=await pick(path.join(input,"合成 数据.tsv"));
  for(const ext of ["csv","tsv","txt","xlsx"]){
   if(mode==="smoke" && ext==="xlsx")break;
   const file=await pick(path.join(input,"预览 表."+ext));
   const result=await start("inspect_file",{path:file});
   assert.equal(result.previewRows,2);
   assert.deepEqual(result.columns,["编号","标签","第一列","第二列"]);
   assert.equal(result.preview[1]["标签"],"乙");
   console.log("PREVIEW",ext,JSON.stringify(result.preview));
  }
  if(mode==="smoke")return;
  await assert.rejects(start("inspect_file",{path:await pick(path.join(input,"坏 表.xlsx"))}));
  const health=await start("health");
  console.log("HEALTH",JSON.stringify(health));
  assert(Object.values(health.packages).every(Boolean)&&Object.values(health.functions).every(Boolean));
  assert.equal(health.loadedModules.length,20);
  if(mode==="relocate"){
   const {id,selection}=JSON.parse(fs.readFileSync(path.join(root,"selection.json")));
   const folderPath=await pick(project,"chooseDirectory");
   const moved=await projects("create",{folderPath,expectedProjectId:id});
   assert.equal(moved.id,id);
   const {workspace,restore}=await projects("open",id,selection);
   assert.equal(workspace.figures.length,5);
   assert(restore.analysisStateRds.startsWith(project) && restore.gseaStateRds.startsWith(project));
   console.log("MOVED",restore);
   const status=await start("restore_state",{parameters:restore});
   assert(status.analysis && status.gsea);
   const fig=await start("visualize",{parameters:{plotType:"gene_volcano",direction:"negative"}});
   const save=async()=>{await select(exportsDir);return call("files","downloadArtifacts",fig.assets,"test")};
   const paths=await save();
   const before=paths.map(f=>fs.readFileSync(f));
   assert.equal(paths.length,3);
   assert.deepEqual(await save(),paths);
   const conflict=path.join(exportsDir,"test_PDF.pdf");
   fs.renameSync(conflict,conflict+".old");
   fs.mkdirSync(conflict);
   await assert.rejects(save());
   for(let i=0;i<paths.length;i++)if(paths[i]!==conflict)assert.deepEqual(before[i],fs.readFileSync(paths[i]));
   fs.rmdirSync(conflict);
   fs.renameSync(conflict+".old",conflict);
   assert.deepEqual(await save(),paths);
   console.log("EXPORT overwrite, directory conflict, recovery passed");
   await page.reload();
   await page.waitForFunction(()=>!!document.querySelector(".workspace-sidebar"),null,{timeout:10000});
   await page.waitForTimeout(750);
   await page.screenshot({path:path.join(root,"moved.png")});
   console.log("Native menu",await app.evaluate(({Menu,BrowserWindow})=>{
    const win=BrowserWindow.getAllWindows()[0], item=Menu.getApplicationMenu().getMenuItemById("settings");
    win.focus();
    win.webContents.focus();
    for(const type of ["keyDown","keyUp"])win.webContents.sendInputEvent({type,keyCode:",",modifiers:["control"]});
    return [item.enabled,item.accelerator,win.isFocused()];
   }));
   await page.waitForTimeout(600);
   if(!await page.locator(".preferences").count()){
    console.log("Synthetic key not routed, invoking menu directly");
    await app.evaluate(({Menu})=>Menu.getApplicationMenu().getMenuItemById("settings").click());
   }
   await page.locator(".preferences").waitFor({timeout:5000});
   for(const theme of ["light","dark","system"]){
    await page.locator('input[value="'+theme+'"]').evaluate(e=>e.click());
    await page.waitForTimeout(300);
    assert.equal(await app.evaluate(({nativeTheme})=>nativeTheme.themeSource),theme);
   }
   console.log("Settings menu and system/light/dark passed");
   return;
  }
  if(mode==="reopen"){
   const {id,selection}=JSON.parse(fs.readFileSync(path.join(root,"selection.json")));
   const {workspace:old,restore}=await projects("open",id,selection);
   const status=await start("restore_state",{parameters:restore});
   console.log("RESTORE",status);
   assert(status.analysis && status.gsea);
   assert.equal(old.figures.length,5);
   assert.equal(old.analysis.tables.mageckGenes.length,100);
   assert.equal(old.analysis.checkpointId,old.gsea.screenCheckpointId);
   console.log("REOPEN",old.analysis.checkpointId,old.gsea.checkpointId);
   await projects("delete",id);
   assert(fs.existsSync(path.join(project,"manifest.json")));
   console.log("REMOVED REGISTRY ONLY");
   return;
  }
  const folderPath=await pick(project,"chooseDirectory");
  const {id}=await projects("create",{folderPath});
  console.log("PROJECT",id,folderPath);
  await page.evaluate(()=>{window.testProgress=[];window.atop.onProgress(e=>window.testProgress.push(e.message))});
  const params={condition1_replicate_cols:["A1","A2"],condition2_replicate_cols:["B1","B2"],comparison_mode:"paired",N_perm:1000};
  console.log("NCS", await start("preview_ncs",{path:matrix,parameters:params}));
  for(const [comparison_mode,user_engine_choice] of [["shared_baseline","cpp"],["group_means","r_parallel"],["paired","cpp"]]){
   const parameters={...params,user_engine_choice,comparison_mode,condition2_replicate_cols:comparison_mode==="shared_baseline"?["B1"]:params.condition2_replicate_cols,run_mageck:comparison_mode==="paired"};
   const analysis=await start("process_data",{path:matrix,parameters,progressToken:"qa"});
   console.log("RUN",comparison_mode,user_engine_choice,analysis.summary.geneRows,JSON.stringify(analysis.summary.parameters));
   assert.equal(analysis.summary.geneRows,100);
   assert.equal(analysis.summary.parameters.permutation_engine_used,user_engine_choice==="cpp"?"C++17":"R parallel");
   assert(!analysis.summary.parameters.cpp_fallback_reason);
   assert.equal(analysis.summary.parameters.user_engine_choice,user_engine_choice);
   const saved=await projects("saveAnalysis",{projectId:id,sourcePath:matrix,analysisName:"重复名称",analysis});
   if(!parameters.run_mageck)continue;
   assert.equal(analysis.tables.mageckGenes.length,100);
   assert.equal(analysis.tables.mageckGuides.length,400);
   const parent={projectId:id,analysisId:saved.analysisId,screenResultFile:saved.screenResultFile};
   const gmtPath=await pick(path.join(input,"分组 集.gmt"),"chooseGmtFile");
   let child;
   for(let i=0;i<2;i++){
    const gsea=await start("gsea",{gmtPath,parameters:{clp_n_permutations:1000}});
    console.log("GSEA",gsea.positive.length,gsea.negative.length,gsea.screenCheckpointId);
    assert.equal(gsea.screenCheckpointId,analysis.checkpointId);
    assert(gsea.positive.length>0);
    const savedG=await projects("saveGsea",{...parent,gmtPath,gsea,gseaName:"同名分支",config:{}});
    if(!i)child=savedG;else assert.notEqual(child.gseaId,savedG.gseaId);
    if(!i)for(const plotType of ["gene_ranking","gene_volcano","sgrna_paired","gsea_lollipop","gsea_running"]){
     const visualization=await start("visualize",{parameters:{plotType,targetGene:"X050",showSgrnaNumbers:true,pairedDashDirection:"increase"}});
     const {assets}=visualization;
     await select(null);
     assert.deepEqual(await call("files","downloadArtifacts",assets,plotType),[]);
     await select(exportsDir);
     const files=await call("files","downloadArtifacts",assets,plotType);
     assert.equal(files.length,3);
     for(const f of files){
      const bytes=fs.readFileSync(f);
      assert(bytes.length>200);
      assert(f.endsWith(".png")?bytes.readUInt32BE(0)===0x89504e47:f.endsWith(".pdf")?bytes.toString("ascii",0,4)==="%PDF":bytes.toString().includes("<svg"));
     }
     console.log("EXPORT",plotType,files.map(f=>fs.statSync(f).size));
     await projects("saveVisualization",{...parent,visualization,...(plotType.startsWith("gsea")?{gseaResultFile:child.gseaResultFile}:{})});
    }
   }
   const selection={analysisId:parent.analysisId,gseaId:child.gseaId};
   const {workspace:result}=await projects("open",id,selection);
   assert.equal(result.figures.length,5);
   assert.equal(result.gsea.checkpointId,child.gsea.checkpointId);
   fs.writeFileSync(path.join(root,"selection.json"),JSON.stringify({id,selection}));
   console.log("HISTORY",result.gsea.checkpointId);
  }
  const progress=await page.evaluate(()=>window.testProgress);
  assert(progress.length>0 && !progress.some(s=>s.includes("switching to R")));
  console.log("PROGRESS",progress.length,progress.filter(s=>s.includes("Engine")));
 } finally {await app.close();}
}
run().then(()=>console.log("PASS",mode)).catch(e=>{console.error(e);process.exitCode=1});
