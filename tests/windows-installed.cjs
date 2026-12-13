const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
const {createHash}=require("node:crypto");
const [dir,project,saved]=process.argv.slice(2);
const source=path.resolve("release",require("../package.json").version,"win-unpacked");
function inventory(root){
 const result={};
 function visit(dir){
  for(const item of fs.readdirSync(dir,{withFileTypes:true})){
   const file=path.join(dir,item.name);
   if(item.isDirectory())visit(file);
   else{
    assert(item.isFile(),file);
    result[path.relative(root,file)]=createHash("sha256").update(fs.readFileSync(file)).digest("hex");
   }
  }
 }
 visit(root);
 return result;
}
const expected=inventory(source),actual=inventory(dir);
assert(actual["Uninstall ATOP SCREEN.exe"]);
delete actual["Uninstall ATOP SCREEN.exe"];
assert.equal(Object.keys(actual).length,Object.keys(expected).length);
for(const file of Object.keys(expected))assert.equal(actual[file],expected[file],file);
console.log("PASS all",Object.keys(expected).length,"installed files match unpacked SHA-256.");
const snapshot=inventory(project);
assert(snapshot["manifest.json"]);
if(fs.existsSync(saved))assert.deepEqual(snapshot,JSON.parse(fs.readFileSync(saved)));
else fs.writeFileSync(saved,JSON.stringify(snapshot,null,2));
console.log("PASS project inventory",Object.keys(snapshot).length);
