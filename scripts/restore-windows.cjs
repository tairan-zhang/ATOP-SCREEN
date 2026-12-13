const fs = require("node:fs");
const path = require("node:path");
const {createHash} = require("node:crypto");
const {spawn,execFileSync} = require("node:child_process");
const assert = require("node:assert/strict");
process.chdir(path.resolve(__dirname,".."));
const root = path.resolve("packaging/runtime/windows-x64/runtime/R");
const bin = path.join(root,"bin");
const library = path.join(root,"library");
const log = path.resolve(".cache/install");
fs.mkdirSync(log,{recursive:true});
const env = {...process.env, R_HOME:root, R_LIBS:library, R_LIBS_USER:library, R_LIBS_SITE:"",
    MAKEFLAGS:process.env.MAKEFLAGS || "-j2", R_ENVIRON_USER:"NUL", R_PROFILE_USER:"NUL",
    PATH:[path.join(bin,"x64"),bin,process.env.Path || process.env.PATH].join(";")};
delete env.Path;
for (const key of Object.keys(env)) if (/^(LC_|LANG$)/i.test(key)) delete env[key];
const run = (...args)=>execFileSync(path.join(bin,"Rscript.exe"),["--vanilla",...args],{env,stdio:"inherit"});
run("-e",'stopifnot(as.character(getRversion())=="4.6.1", .Machine$sizeof.pointer==8L)');
const src = "packaging/sources";
const sums = fs.readFileSync(src+"/SHA256SUMS","utf8").trim().split(/\r?\n/);
assert.equal(sums.length,203);
const files = new Map();
for(const row of sums){
    const [sha,file]=row.split("  ");
    const archive=path.resolve(src,file);
    assert.equal(createHash("sha256").update(fs.readFileSync(archive)).digest("hex"),sha,file);
    files.set(path.basename(file),archive);
}
const records = JSON.parse(fs.readFileSync("renv.lock")).Packages;
const pending = new Set(Object.keys(records));
assert.equal(pending.size,202);
function matches(p){
    const file=path.join(library,p,"DESCRIPTION");
    if(!fs.existsSync(file))return false;
    const content=fs.readFileSync(file,"utf8");
    const {Version,RemoteSha}=records[p];
    return /^Version:\s*(\S+)/m.exec(content)?.[1]===Version &&
        (!RemoteSha || /^RemoteSha:\s*(\S+)/m.exec(content)?.[1]===RemoteSha);
}
for(const p of pending) if(matches(p))pending.delete(p);
const running=new Set(), failed=new Set();
const max=Number(process.env.ATOP_BUILD_JOBS || 6);
assert(Number.isInteger(max) && max>0);
const degree=p=>Object.values(records).filter(r=>r.Requirements?.includes(p)).length;
const order=[...pending].sort((a,b)=>degree(b)-degree(a));
function dispatch(){
    for(const p of order){
        if(running.size>=max)return;
        if(!pending.has(p)||running.has(p)||failed.has(p)||records[p].Requirements?.some(x=>pending.has(x)))continue;
        const {Version,RemoteSha}=records[p];
        let archive=files.get(p+"_"+Version+".tar.gz");
        assert(archive,p);
        if(RemoteSha){
            const dir=fs.mkdtempSync(log+"/src-");
            run("-e", 'a<-commandArgs(TRUE);source("scripts/runtime-package-set.R");r<-list(Package=a[1],Version=a[2],RemoteSha=a[3]);s<-runtime_stage_git_source(r,a[4],runtime_git_archive_root(r,a[4]),a[5]);stopifnot(file.rename(s,file.path(a[5],a[1])))',p,Version,RemoteSha,archive,dir);
            archive=path.join(dir,p);
        }
        running.add(p);
        const fd=fs.openSync(log+"/"+p+".log","w");
        const child=spawn(path.join(bin,"R.exe"),["CMD","INSTALL","--no-multiarch","--pkglock","-l",library,archive],
            {env,stdio:["ignore",fd,fd],windowsHide:true});
        fs.closeSync(fd);
        child.on("close",code=>{
            running.delete(p);
            if(code===0 && matches(p))pending.delete(p);else failed.add(p);
            console.log(new Date().toISOString(),p,code,failed.has(p)?"FAILED":"OK",pending.size,"pending");
            dispatch();
        });
    }
    if(!running.size){
        if(pending.size){console.error("Unresolved", [...pending]);process.exitCode=1;return;}
        run("scripts/restore-r-runtime.R","--library="+library);
    }
}
dispatch();
