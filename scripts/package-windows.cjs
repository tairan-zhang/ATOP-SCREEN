"use strict";
const fs = require("node:fs");
const path = require("node:path");
const {createHash}=require("node:crypto");
const {execFileSync}=require("node:child_process");
const assert=require("node:assert/strict");
process.chdir(path.resolve(__dirname,".."));
assert.equal(process.platform,"win32");
assert.equal(process.arch,"x64");
const pkg=require("../package.json");
const stage="packaging/runtime/windows-x64";
const out=path.resolve("release",pkg.version,"win-unpacked");
const sha=file=>createHash("sha256").update(fs.readFileSync(file)).digest("hex");
const write=(file,object)=>{fs.mkdirSync(path.dirname(file),{recursive:true});fs.writeFileSync(file, JSON.stringify(object,null,2)+"\n")};
const json=file=>JSON.parse(fs.readFileSync(file,"utf8"));
const run=(cmd,args,env=process.env)=>execFileSync(cmd,args,{env,stdio:"inherit",windowsHide:true});
const node=(...args)=>run(process.execPath,args);
const config=".cache/windows-builder.json";
function plan(){
 const {mac,dmg,afterPack,...build}=pkg.build;
 build.extraResources=build.extraResources.filter(e=>e.to!=="atop/runtime-manifest.json");
 for(const name of ["runtime/R","analysis/lib","mageck","locks","notices","runtime-manifest.json"])
    build.extraResources.push({from:stage+"/"+name,to:"atop/"+name});
 build.win={target:["nsis"],icon:"packaging/icons/ATOP.ico",artifactName:"ATOP-SCREEN-$"+"{version}-windows-x64-setup.$"+"{ext}"};
 build.nsis={multiLanguageInstaller:false,installerLanguages:["en_US"],language:"1033",oneClick:false,perMachine:false,allowToChangeInstallationDirectory:true,deleteAppDataOnUninstall:false,runAfterFinish:false};
 if(fs.existsSync("node_modules/electron/dist/electron.exe")){
    assert.equal(fs.readFileSync("node_modules/electron/dist/version","utf8").trim(),pkg.devDependencies.electron);
    build.electronDist="node_modules/electron/dist";
 }
 write(config,build);
}
const dll="analysis/lib/atop_permutation_engine.dll";
const required=["runtime/R/bin/Rscript.exe","runtime/R/bin/x64/R.dll",dll,"mageck/bin/python.exe","mageck/bin/RRA.exe"];
function check(root){
 for(const item of required){
    const b=fs.readFileSync(path.join(root,item));
    const n=b.readUInt32LE(60);
    assert(b.readUInt16LE(0)===0x5a4d && b.readUInt32LE(n)===0x4550 && b.readUInt16LE(n+4)===0x8664 && b.readUInt16LE(n+24)===0x20b,item);
 }
 assert(!fs.readdirSync(root+"/runtime/R/library").some(x=>x.startsWith("00LOCK")));
 assert(fs.statSync(root+"/mageck/bin/mageck").size);
 const records=json("renv.lock").Packages;
 assert.equal(Object.keys(records).length,202);
 for(const [name,r] of Object.entries(records)){
    const text=fs.readFileSync(root+"/runtime/R/library/"+name+"/DESCRIPTION","utf8");
    assert.equal(/^Version:\s*(\S+)/m.exec(text)?.[1],r.Version,name);
    if(r.RemoteSha)assert.equal(/^RemoteSha:\s*(\S+)/m.exec(text)?.[1],r.RemoteSha,name);
 }
}
function lock(){
 check(stage);
 // Match the Mac dependency closure for unpinned extras. Keep every locked package.
 const translations=stage+"/runtime/R/library/translations";
 if(fs.existsSync(translations)){
   run(stage+"/runtime/R/bin/Rscript.exe",["--vanilla","-e",
     'source("scripts/runtime-package-set.R"); ip<-installed.packages(lib.loc=.Library); needed<-runtime_required_packages("packages/analysis-engine/DESCRIPTION",ip); stopifnot(!("translations" %in% needed),ip["translations","Version"]=="4.6.1",is.null(jsonlite::read_json("renv.lock")$Packages$translations)); cat(length(needed),"required. Excluding unpinned R message translations as on macOS.\\n")']);
   fs.mkdirSync(".cache",{recursive:true});
   fs.renameSync(translations,fs.mkdtempSync(".cache/optional-")+"/translations");
 }
 const {schemaVersion,rVersion,bioconductorVersion,gseaVisSource,gseaVisCommit,retainedCapabilities,rLockfile}=json("packaging/runtime-manifest.json");
 const manifest={schemaVersion,platform:"windows-x64",rVersion,bioconductorVersion,gseaVisSource,gseaVisCommit,
    excludedOptionalPackages:["translations"],runtimeRoot:"runtime/R",libraryPath:"library",cppEngineLibrary:dll,rLockfile,windowsLock:"locks/windows-x64.json",
    mageck:{version:"0.5.9.5",mode:"test (RRA)",python:"mageck/bin/python.exe",cli:"mageck/bin/mageck",rra:"mageck/bin/RRA.exe"},
    retainedCapabilities:[...retainedCapabilities,"r-parallel","mageck-rra","project-history","csv-tsv-txt-import","tables","gene-ranking","gene-volcano","paired-counts","gsea-lollipop","gsea-running","appearance","keyboard-navigation"]};
 write(stage+"/runtime-manifest.json",manifest);
 fs.mkdirSync(stage+"/notices",{recursive:true});
 fs.writeFileSync(stage+"/notices/windows.txt",[
  "ATOP SCREEN "+pkg.version+" - see ../LICENSE. Electron and Chromium notices are beside the application.",
  "R 4.6.1 - runtime/R/COPYING, runtime/R/share/licenses and package DESCRIPTION, LICENSE and NOTICE files.",
  "Bioconductor 3.23 and CRAN package versions are in renv.lock.",
  "Python 3.12.10 - mageck/bin/LICENSE.txt. NumPy and SciPy - see their .dist-info directories.",
  "MAGeCK / RRA 0.5.9.5 - mageck/MAGeCK-LICENSE. Windows adaptations in scripts/prepare-windows.py.",
  "Local research build. See locks/windows-x64.json for sources and integrity information."
 ].join("\r\n")+"\r\n");
 const files=[];
 function visit(rel){
   for(const e of fs.readdirSync(path.join(stage,rel),{withFileTypes:true})){
     const file=rel?rel+"/"+e.name:e.name;
     if(file==="locks/windows-x64.json")continue;
     if(e.isDirectory())visit(file);
     else {assert(e.isFile(),file);files.push({file,sha256:sha(path.join(stage,file))});}
   }
 }
 visit("");
 const sources=json("packaging/locks/windows-inputs.json");
 const buildFiles=["scripts/prepare-windows.py","scripts/restore-windows.cjs","scripts/build-windows-cpp-engine.R","packaging/sources/SHA256SUMS","renv.lock","package-lock.json","web/package-lock.json"];
 write(stage+"/locks/windows-x64.json",{sources,compiler:execFileSync("g++.exe",["--version"],{encoding:"utf8"}).split(/\r?\n/)[0],
   patches:["RRA: -include cstring -static","MAGeCK fileOps: native file operations and absolute executable"],buildFiles:buildFiles.map(file=>({file,sha256:sha(file)})),files});
 console.log("Locked",files.length,"runtime files");
}
function verify(root){
 check(root);
 const lock=json(root+"/locks/windows-x64.json");
 const names=new Set();
 for(const {file,sha256} of lock.files){
   assert(!path.isAbsolute(file)&&!file.includes(".."+"/")&&!file.includes("\\")&&!names.has(file));
   assert.equal(sha(path.join(root,file)),sha256,file);
   names.add(file);
 }
 for(const file of [...required,"mageck/bin/mageck","runtime-manifest.json","notices/windows.txt"])assert(names.has(file),file);
 if(root!==stage){
   assert.equal(sha(root+"/locks/windows-x64.json"),sha(stage+"/locks/windows-x64.json"));
   assert.equal(sha(root+"/renv.lock"),sha("renv.lock"));
 }
 console.log("Verified",names.size,"runtime files",root);
}
function builder(...args){node("node_modules/electron-builder/cli.js","--config",config,"--win",...args,"--x64","--publish","never")}
const mode=process.argv[2]||"unpacked";
if(mode==="lock")lock();
else if(mode==="plan")plan();
else if(mode==="check")verify(process.argv[3]||stage);
else if(mode==="unpacked"){
 node("scripts/check-release-version.cjs");
 verify(stage);
 assert(fs.existsSync("dist/preload.cjs")&&!fs.existsSync("dist/atop-toolbar.node"));
 plan();builder("--dir");verify(out+"/resources/atop");
}else if(mode==="nsis"){
 verify(out+"/resources/atop");plan();builder("nsis","--prepackaged",out);
 const name="ATOP-SCREEN-"+pkg.version+"-windows-x64-setup.exe";
 const file=path.resolve(out,"..",name);
 fs.writeFileSync(file+".sha256",sha(file)+"  "+name+"\n");
 console.log(file,fs.statSync(file).size,sha(file));
}else throw Error("Unknown Windows build mode");
