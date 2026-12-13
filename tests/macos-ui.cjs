const assert = require("node:assert/strict");
const { app, BrowserWindow, ipcMain, nativeTheme } = require("electron");
const fs = require("node:fs"),
  path = require("node:path");
fs.mkdirSync(".cache", { recursive: true });
app.setPath("userData", fs.mkdtempSync(path.resolve(".cache/qa-")));
app.dock?.hide();
const { projects, analysis, files } = require("../electron/ipc/channels.json");
const project = {
  name: "Screen 01",
  id: "demo",
  workspacePath: "/Demo",
  updatedAt: new Date().toISOString(),
  analyses: [],
};
const rows = Array.from({ length: 31 }, (_, i) => ({
  id: "Sample " + i,
  label: "Group " + i,
  A: i,
  B: 100 - i,
  C: i + 100,
  D: 12,
  E: 20,
  F: 21,
  G: 17,
  H: i === 17 ? 1234.567891 : 19,
}));
let empty = false,
  fail = false,
  saved = false;
let extra = null,
  denyRemoval = false,
  created,
  lastSelection;
ipcMain.handle(projects.list, () => (empty ? [] : extra ? [project, extra] : [project]));
ipcMain.handle(projects.delete, (_, id) => {
  if (denyRemoval || id !== extra?.id) return false;
  extra = null;
  return true;
});
ipcMain.handle(projects.create, (_, payload) => {
  created = payload;
  empty = false;
  return project;
});
ipcMain.handle(projects.open, (_, id, selection) => {
  lastSelection = selection;
  return fail
    ? Promise.reject(new Error("Unavailable folder"))
    : {
        project,
        restore: {},
        workspace: {
          activeAnalysisId: selection?.analysisId ?? null,
          activeGseaId: selection?.gseaId ?? null,
          history: [],
          screenPath: "",
          figures: saved
            ? [
                {
                  visualization: { plotType: "gene_volcano" },
                  artifact: { id: "mock", title: "Example Figure", paths: { svg: "/Demo/example.svg" } },
                },
              ]
            : [],
          ...(saved
            ? {
                analysis: {
                  tables: {
                    genes: rows,
                    sgrna: Array.from({ length: 100000 }, (_, i) => ({ id: "Item " + i, A: i })),
                  },
                  pairedCountColumns: { columns: ["First", "Second"], defaultFirst: "First", defaultSecond: "Second" },
                  summary: { parameters: { gene_col: "label" } },
                },
                gsea: { positive: rows, negative: rows, parameters: {} },
              }
            : {}),
        },
      };
});
let ready = false;
let held = null;
let lastPlot;
ipcMain.handle(analysis.start, (_, p) => {
  if (p.command === "health") {
    return { status: "ready", rVersion: "4.6.1", functions: {}, loadedModules: [] };
  }
  if (p.command === "restore_state") return { analysis: ready, gsea: ready };
  if (p.command === "inspect_file")
    return { fileName: "example.tsv", columns: Object.keys(rows[0]), preview: rows };
  if (p.command === "visualize") lastPlot = p.parameters;
  // Only exercise the busy and error UI. Never call the analysis service.
  return new Promise((_, reject) => {
    held = () => reject(new Error("Test service unavailable"));
  });
});
let previewFails = true;
ipcMain.handle(files.chooseGmtFile, () => "/Demo/example.gmt");
let exportMode = "cancel";
ipcMain.handle(files.readAssetBytes, () => {
  if (previewFails) throw new Error("Preview file unavailable");
  return {
    mimeType: "image/svg+xml",
    bytes: Buffer.from(
      '<svg xmlns="http://www.w3.org/2000/svg" width="80" height="80"><circle cx="40" cy="40" r="20" fill="blue"/></svg>',
    ),
  };
});
ipcMain.handle(files.downloadArtifacts, () => {
  if (exportMode === "error") throw new Error("Folder unavailable");
  return exportMode === "cancel" ? [] : ["/Demo/Exports/Example.svg"];
});
let chosen = null;
ipcMain.handle(files.chooseDirectory, () => chosen);
ipcMain.handle(projects.inspectFolder, (_, folderPath) => {
  if (folderPath === "/Unavailable") throw new Error("Folder no longer available");
  return folderPath === project.workspacePath
    ? { name: project.name, project, existing: true, folderPath }
    : { name: "New project", existing: false, hasOtherFiles: true, folderPath };
});
ipcMain.handle(files.chooseInputFile, () => "/Demo/example.tsv");
const delay = (ms) => new Promise((r) => setTimeout(r, ms));
app
  .whenReady()
  .then(async () => {
    nativeTheme.themeSource = "light";
    const win = require("../electron/main/window-manager.cjs").createMainWindow({
      BrowserWindow,
      app,
      preload: path.resolve("dist/preload.cjs"),
    });
    win.removeAllListeners("ready-to-show");
    if (process.platform !== "win32") win.setOpacity(0);
    win.showInactive();
    win.setSize(1120, 700);
    require("../electron/main/application-menu.cjs").installApplicationMenu(win);
    const menu = require("electron").Menu.getApplicationMenu();
    const item = (id) => menu.getMenuItemById(id);
    const wc = win.webContents,
      run = (s) => wc.executeJavaScript(s);
    wc.setBackgroundThrottling(false);
    wc.on("console-message", (event) => console.log(event.message.slice(0, 180)));
    await win.loadFile(path.resolve("dist/index.html"));
    const accessibility = {};
    async function inspectControls(name) {
      const attached = wc.debugger.isAttached();
      if (!attached) wc.debugger.attach();
      try {
        const { nodes } = await wc.debugger.sendCommand("Accessibility.getFullAXTree");
        const controls = nodes.filter(
          (node) =>
            !node.ignored &&
            [
              "button",
              "checkbox",
              "radio",
              "treeitem",
              "combobox",
              "textbox",
              "spinbutton",
              "searchbox",
              "switch",
              "slider",
            ].includes(node.role?.value),
        );
        accessibility[name] = controls.map((node) => [
          node.role.value,
          node.name?.value || "",
          node.properties?.find((prop) => prop.name === "disabled")?.value.value || false,
        ]);
        const missing = controls.filter((node) => !node.name?.value);
        if (missing.length)
          console.log(
            "unnamed",
            name,
            missing.map((node) => [node.role?.value, node.backendDOMNodeId]),
          );
        fs.writeFileSync(".cache/ui-controls.json", JSON.stringify(accessibility, null, 2));
      } finally {
        if (!attached) wc.debugger.detach();
      }
    }
    async function shot(name) {
      await delay(500);
      await inspectControls(name);
      for (let attempt = 0; ; attempt++) {
        wc.invalidate();
        await delay(150);
        try {
          const pic = await wc.capturePage();
          fs.writeFileSync(".cache/" + name + ".png", pic.resize({ width: 1000 }).toPNG());
          return;
        } catch (error) {
          if (!["UnknownVizError", "Current display surface not available for capture"].includes(error.message) || attempt === 2) throw error;
        }
      }
    }
    const buttonAudit = {};
    const checkButton = async (name, selector, primary, height = 28) => {
      const state = await run(`(()=>{
        const el=document.querySelector(${JSON.stringify(selector)});
        const style=getComputedStyle(el);
        const rgb=value=>{const c=document.createElement("canvas").getContext("2d");c.fillStyle=value;c.fillRect(0,0,1,1);return [...c.getImageData(0,0,1,1).data].slice(0,3)};
        return {name:el.innerText,fg:rgb(style.color),bg:rgb(style.backgroundColor),tint:rgb(style.getPropertyValue("--button-accent")||${process.platform==="win32"?'"#0071e3"':'""'}),height:el.offsetHeight,font:style.fontSize,disabled:el.disabled};
      })()`);
      console.log("button", name, JSON.stringify(state));
      buttonAudit[name] = state;
      fs.writeFileSync(".cache/button-states.json", JSON.stringify(buttonAudit, null, 2));
      assert.equal(state.height, height, name + " height");
      assert.equal(state.font, "13px");
      if (primary) {
        assert.deepEqual(state.bg, state.tint, name + " tint");
        const lum = (rgb) =>
          rgb
            .map((x) => x / 255)
            .map((x) => (x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4))
            .reduce((a, v, i) => a + v * [0.2126, 0.7152, 0.0722][i], 0);
        const contrast = (lum(state.fg) + 0.05) / (lum(state.bg) + 0.05);
        assert.ok(Math.max(contrast, 1 / contrast) >= 4.5, name + " contrast");
      } else assert.notDeepEqual(state.bg, state.tint);
    };
    // loadFile can finish before React has restored the first workspace.
    const readyBy = Date.now() + 5000;
    while (!(await run('!!document.querySelector(".import-view button")'))) {
      assert.ok(Date.now() < readyBy, "Import view did not mount");
      await delay(50);
    }
    await shot("start");
    await checkButton("import", ".import-view button", true);
    console.log("native items", win.atopToolbarItems, await run("document.documentElement.className"));
    const dropped = path.join(app.getPath("userData"), "example.tsv");
    fs.writeFileSync(dropped, "id\tlabel\nA\tB\n");
    let accepted;
    const handlers = {};
    const access = require("../electron/main/file-access.cjs").createFileAccess({});
    require("../electron/ipc/files.handlers.cjs").registerFileHandlers({
      getWindow: () => win,
      ipcMain: { handle: (id, handler) => (handlers[id] = handler) },
      fileAccess: access,
      screenExtensions: ["tsv"],
      figureFiles: {},
    });
    ipcMain.handle(
      files.acceptDrop,
      (event, kind, file) => (accepted = handlers[files.acceptDrop](event, kind, file)),
    );
    wc.debugger.attach();
    const point = await run(
      `(()=>{const box=document.querySelector("[data-file-drop]").getBoundingClientRect();return {x:box.left+50,y:box.top+100}})()`,
    );
    for (const type of ["dragEnter", "dragOver", "drop"])
      await wc.debugger.sendCommand("Input.dispatchDragEvent", {
        type,
        ...point,
        data: { items: [], files: [dropped], dragOperationsMask: 1 },
      });
    wc.debugger.detach();
    await shot("table");
    assert.equal(accepted, dropped);
    console.log("trusted file drop passed");
    await run('document.querySelector(".file-picker button").click()');
    await delay(300);
    assert.equal(
      await run('document.querySelector(".parameter-pane select").labels[0].innerText'),
      "sgRNA identifier",
    );
    const measure = async () => {
      const layout = await run(`(()=>{
     const pane=document.querySelector(".data-table-wrap"), canvas=document.querySelector(".result-canvas")
     const box=pane.getBoundingClientRect()
     const bar=document.querySelector(".table-pagination"), foot=bar.getBoundingClientRect()
     return {viewport:[innerWidth,innerHeight],dpr:devicePixelRatio,visible:[...pane.querySelectorAll('tbody tr[aria-rowindex]')].filter(row=>row.getBoundingClientRect().top>=box.top+29 && row.getBoundingClientRect().bottom<=box.top+pane.clientHeight+1).length,height:box.height, gap:foot.top-box.bottom,footerGap:canvas.getBoundingClientRect().bottom-foot.bottom, overflow:bar.scrollWidth-bar.clientWidth,footerHeight:foot.height,outer:canvas.scrollHeight-canvas.clientHeight,rows:document.querySelectorAll("tbody tr[aria-rowindex]").length,head:document.querySelector("th").getBoundingClientRect().top-box.top,inner:pane.clientHeight, end:document.querySelector("tbody tr:last-child").getBoundingClientRect().bottom-box.top}
   })()`);
      console.log("layout", JSON.stringify(layout));
      assert.ok(Math.abs(layout.gap) <= 1);
      assert.ok(Math.abs(layout.footerGap) <= 1);
      assert.ok(layout.overflow <= 1);
      assert.ok(layout.outer <= 1);
      assert.ok(Math.abs(layout.head) <= 2);
      return layout;
    };
    const pageSize = async (size) => {
      await run(`{const select=document.querySelector(".table-pagination select");
        select.value="${size}";select.dispatchEvent(new Event("change",{bubbles:true}))}`);
      await delay(120);
    };
    const jump = async (number) => {
      await run(`{const field=document.querySelector(".page-navigation input");
        field.focus();field.value=${JSON.stringify(String(number))};
        field.dispatchEvent(new KeyboardEvent("keydown",{key:"Enter",bubbles:true,cancelable:true}))}`);
      await delay(150);
    };
    const turnPage = async (direction) => {
      await run(`document.querySelector('[aria-label="${direction} page"]').click()`);
      await delay(150);
    };
    const rangeText = () => run('document.querySelector(".page-range").textContent');
    const checkFailure = async (selector, name) => {
      held = null;
      assert.ok(
        await run(`document.querySelector(${JSON.stringify(selector)}).matches(":enabled")`),
        name + " available",
      );
      await run(`document.querySelector(${JSON.stringify(selector)}).click()`);
      await delay(220);
      assert.equal(typeof held, "function", name + " routed to test double");
      assert.ok(await run(`document.querySelector(${JSON.stringify(selector)}).disabled`), name + " busy");
      held();
      await delay(280);
      assert.ok(
        await run(
          'document.querySelector(".parameter-scroll").innerText.includes("Test service unavailable")',
        ),
        name + " error",
      );
      assert.ok(
        await run(`document.querySelector(${JSON.stringify(selector)}).matches(":enabled")`),
        name + " restored",
      );
      await inspectControls(name + "-failure");
    };
    const exerciseFields = async (name) => {
      const fields = await run(`(async()=>{
        const pane=document.querySelector(".parameter-scroll");
        const frames=()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
        const tested=[];
        for(const field of pane.querySelectorAll('input[type=number]:enabled')) {
          if (!field.getClientRects().length) continue;
          const before=field.value, label=field.labels[0]?.textContent;
          field.focus();
          Object.getOwnPropertyDescriptor(HTMLInputElement.prototype,"value").set.call(field,"");
          field.dispatchEvent(new Event("input",{bubbles:true}));
          await frames();
          if(field.ariaInvalid!=="true") throw new Error("No validation for "+label);
          field.dispatchEvent(new KeyboardEvent("keydown",{key:"Escape",bubbles:true}));
          await frames();
          if(field.value!==before || field.ariaInvalid==="true") throw new Error("Restore failed for "+label+JSON.stringify({before,after:field.value,valid:field.ariaInvalid,connected:field.isConnected,focus:field===document.activeElement}));
          tested.push(label);
        }
        for(const box of pane.querySelectorAll('[role=checkbox]:enabled')) {
          const before=box.ariaChecked;
          box.click();await frames();
          if(box.ariaChecked===before) throw new Error("Checkbox unchanged");
          box.click();await frames();
          if(box.ariaChecked!==before) throw new Error("Checkbox not restored");
          tested.push(box.getAttribute("aria-labelledby") ? document.getElementById(box.getAttribute("aria-labelledby"))?.innerText : "checkbox");
        }
        document.activeElement.blur();pane.scrollTop=0;
        return tested;
      })()`);
      assert.ok(fields.length > 0, name + " editable fields");
      console.log("fields", name, JSON.stringify(fields));
      await inspectControls(name + "-edited");
    };
    await checkButton("change", ".parameter-pane .file-picker button", false, 24);
    await checkButton("run", ".run-action button", true);
    const initial = await measure();
    assert.equal(initial.rows, 31);
    assert.equal(await rangeText(), "1–31 of 31");
    assert.equal(await run('document.querySelector(".table-pagination select").value'), "50");
    assert.equal(await run('document.querySelectorAll(".page-navigation button:disabled").length'), 2);
    const press = async (key) => {
      await run(
        `document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:${JSON.stringify(key)},bubbles:true,cancelable:true}))`,
      );
      await delay(80);
    };
    const selected = () => run("getSelection().toString()");
    await run('document.querySelector(".data-table-wrap").focus()');
    await press("Enter");
    assert.equal(await selected(), "Sample 0");
    await press("ArrowDown");
    await press("ArrowRight");
    assert.equal(await selected(), "Group 1");
    await press("End");
    assert.equal(await selected(), "19");
    await press("Home");
    await press("ArrowUp");
    assert.equal(await selected(), "Sample 0");
    await press("Escape");
    assert.equal(await selected(), "");
    const { Menu } = require("electron");
    const originalPopup = Menu.prototype.popup;
    let contextItems;
    try {
      Menu.prototype.popup = function () {
        contextItems = this.items.map((i) => [i.role, i.enabled]);
      };
      const pos =
        await run(`(()=>{const r=document.querySelector("tbody tr:nth-child(3) td").getBoundingClientRect();
        return {x:Math.round(r.left+22), y:Math.round(r.top+10)}})()`);
      wc.debugger.attach();
      for (const type of ["mousePressed", "mouseReleased"])
        await wc.debugger.sendCommand("Input.dispatchMouseEvent", {
          type,
          ...pos,
          button: "right",
          clickCount: 1,
        });
      await delay(250);
      assert.equal(await selected(), "Sample 2");
      assert.deepEqual(contextItems, [["copy", true]]);
    } finally {
      Menu.prototype.popup = originalPopup;
      wc.debugger.detach();
    }
    await run("getSelection().removeAllRanges()");
    await pageSize(25);
    await run('document.querySelector(".data-table-wrap").scrollTop=120');
    await turnPage("Next");
    assert.equal(await rangeText(), "26–31 of 31");
    assert.equal(await run('document.querySelector(".data-table-wrap tbody").getAnimations({subtree:true}).length'), 0);
    assert.equal(await run('document.querySelector(".data-table-wrap").scrollTop'), 0);
    assert.equal(await run('document.querySelector("td").innerText'), "Sample 25");
    assert.equal((await measure()).rows, 6);
    await turnPage("Previous");
    assert.equal(await rangeText(), "1–25 of 31");
    await pageSize(10);
    await jump(999);
    assert.equal(await rangeText(), "31–31 of 31");
    await jump("bad");
    assert.equal(await rangeText(), "31–31 of 31");
    await pageSize(50);
    win.setSize(1888, 952);
    await shot("expanded");
    const expanded = await measure();
    assert.ok(expanded.height > initial.height);
    if (expanded.inner >= 774) assert.ok(Math.abs(expanded.end - expanded.inner) <= 2);
    await run('document.querySelector(".data-table-wrap").scrollTop=1e8');
    await delay(150);
    const bottom = await measure();
    assert.ok(Math.abs(bottom.end - bottom.inner) <= 2);
    await run(
      'document.querySelector(".data-table-wrap").scrollTop=0;document.querySelector("th:nth-child(4) button").click()',
    );
    await delay(150);
    assert.equal(await run('document.querySelector("td").innerText'), "Sample 30");
    const firstWidth = () => run('Number(document.querySelector("th [role=separator]").getAttribute("aria-valuenow"))');
    const autoWidth = await firstWidth();
    await run(
      'document.querySelector("th [role=separator]").dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowRight",bubbles:true,cancelable:true}))',
    );
    await delay(100);
    assert.equal(
      await run('document.querySelector("th [role=separator]").getAttribute("aria-valuenow")'),
      String(autoWidth + 8),
    );
    win.setSize(1120, 700);
    await delay(250);
    assert.equal(await firstWidth(), autoWidth + 8);
    await run('document.querySelector("th [role=separator]").focus()');
    await press("Enter");
    assert.ok((await firstWidth()) >= 64 && (await firstWidth()) < autoWidth);
    assert.ok(Math.abs((await firstWidth()) - await run('document.querySelector("th").getBoundingClientRect().width')) < 1);
    await pageSize(10);
    await jump(3);
    assert.equal(await rangeText(), "21–30 of 31");
    assert.equal(item("find").enabled, true);
    await run(`{
      window.filterTransitions = [];
      document.querySelector(".row-filter").addEventListener("transitionrun", e => window.filterTransitions.push(e.propertyName));
    }`);
    item("find").click();
    await delay(200);
    assert.equal(await run("document.activeElement.type"), "search");
    await wc.insertText((1234.567891).toLocaleString(undefined, { maximumFractionDigits: 5 }));
    await delay(280);
    assert.equal(await rangeText(), "1–1 of 1");
    item("find").click();
    await delay(150);
    await wc.insertText("Sample 17");
    await delay(300);
    assert.equal(await run('document.querySelectorAll("tbody tr").length'), 1);
    assert.equal(await rangeText(), "1–1 of 1");
    await wc.insertText("none");
    for (let i = 0; i < 20 && (await rangeText()) !== "0 rows"; i++) await delay(70);
    assert.equal(await rangeText(), "0 rows");
    await run(
      'document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:"Escape",bubbles:true,cancelable:true}))',
    );
    await delay(220);
    assert.equal(await rangeText(), "1–10 of 31");
    await pageSize(50);
    assert.equal(await run('document.querySelectorAll("tbody tr").length'), 31);
    assert.ok(await run('document.querySelector(".row-filter").hidden && document.querySelector(".row-filter").offsetHeight === 0'));
    assert.ok(await run('matchMedia("(prefers-reduced-motion: reduce)").matches || window.filterTransitions.filter(p => p === "height").length >= 2'));
    console.log("table and find passed");
    const disclosures = await run(
      'document.querySelectorAll(".parameter-disclosure button[aria-expanded]").length',
    );
    assert.ok(disclosures > 0);
    await run('document.querySelector(".parameter-disclosure button[aria-expanded]").click()');
    await delay(240);
    assert.equal(
      await run('document.querySelector(".parameter-disclosure button[aria-expanded]").ariaExpanded'),
      "true",
    );
    const replaceText = async (selector, value) => {
      await run(
        `{const input=document.querySelector(${JSON.stringify(selector)});input.focus(); input.select()}`,
      );
      await wc.insertText(value);
      await delay(180);
    };
    const field = ".number-field input";
    const originalValue = await run('document.querySelector(".number-field input").value');
    await replaceText(field, "2");
    assert.ok(
      await run(
        'document.activeElement.ariaInvalid === "true" && !!document.getElementById(document.activeElement.getAttribute("aria-describedby"))',
      ),
    );
    assert.ok(await run('document.querySelector(".run-action button").disabled'));
    await shot("number-error");
    await checkButton("disabled", ".run-action button", false);
    const inspectorFits = () =>
      run(`(()=>{const pane=document.querySelector(".parameter-scroll");
      return pane.scrollWidth <= pane.clientWidth})()`);
    assert.ok(await inspectorFits(), "Validation must not widen the inspector");
    await press("Escape");
    assert.equal(await run("document.activeElement.value"), originalValue);
    assert.ok(await run('!document.querySelector(".number-field .field-error")'));
    const firstInput = ".token-field input";
    assert.ok(await run('document.querySelector(".token-field").clientHeight < 45'));
    await replaceText(firstInput, "zzzz");
    assert.ok(await run('document.body.innerText.includes("No matches")'));
    await press("Escape");
    assert.equal(await run("document.activeElement.ariaExpanded"), "false");
    assert.equal(await run("getComputedStyle(document.activeElement).outlineStyle"), "none");
    await run(`document.querySelector('[aria-label="Move A down"]').focus();document.activeElement.click()`);
    await delay(220);
    assert.equal(await run('document.querySelector(".pair-name").innerText'), "B");
    assert.equal(await run("document.activeElement.ariaLabel"), "Move A down");
    await run(`document.querySelector('[aria-label="Move A up"]').focus();document.activeElement.click()`);
    await delay(220);
    assert.equal(await run('document.querySelector(".pair-name").innerText'), "A");
    assert.equal(await run("document.activeElement.ariaLabel"), "Move A down");
    await run('document.activeElement.blur();document.querySelector(".parameter-scroll").scrollTop=0');
    console.log("number validation, Escape, token search and reordering passed");
    await run('document.querySelectorAll(".parameter-disclosure button[aria-expanded]")[1].click()');
    await delay(450);
    await exerciseFields("inspector");
    await checkFailure(".analysis-form [data-slot=card] > button:not([aria-expanded])", "preview");
    await checkFailure(".analysis-form .run-action button", "submit");
    await run('document.querySelector(".parameter-scroll").scrollTop=0');
    const paneWidth = () => run('document.getElementById("parameter-pane").offsetWidth');
    assert.equal(await paneWidth(), 320);
    await run(`{
   const h=document.querySelector(".workspace-resize-handle")
   const gesture={pointerId:5,button:0,bubbles:true,pointerType:"mouse"}
   h.dispatchEvent(new PointerEvent("pointerdown",{...gesture,clientX:510}))
   window.dispatchEvent(new PointerEvent("pointerup",{...gesture,clientX:460}))
 }`);
    await delay(100);
    assert.equal(await paneWidth(), 370);
    await run(
      `document.querySelector(".workspace-resize-handle").dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowRight",bubbles:true,cancelable:true}))`,
    );
    await delay(120);
    assert.equal(await paneWidth(), 362);
    // Switch attention back to the table. Focused parameter editing should
    // otherwise keep the inspector visible during a resize.
    await run('document.querySelector(".data-table-wrap").focus()');
    win.setSize(900, 580);
    await pageSize(10);
    await shot("narrow");
    await measure();
    assert.equal(await paneWidth(), 0);
    assert.equal(await run('document.querySelector(".workspace-main").offsetLeft'), 0);
    wc.setZoomFactor(1.25);
    await shot("narrow-125");
    await measure();
    wc.setZoomFactor(1.5);
    await shot("narrow-zoom");
    const compact = await measure();
    assert.ok(compact.inner >= 210 && compact.visible >= 6);
    assert.ok(await run(`(()=>{
      const pane=document.querySelector(".data-table-wrap");
      const rows=[...pane.querySelectorAll("tbody tr[aria-rowindex]")];
      return rows.filter(row=>row.getBoundingClientRect().bottom<=pane.getBoundingClientRect().bottom).length>=6
        && pane.scrollWidth <= pane.clientWidth;
    })()`));
    item("inspector").click();
    await shot("narrow-inspector");
    assert.ok(await run(`[...document.querySelectorAll('.table-pagination :is(select,button,input)')].every(node=>{
      const box=node.getBoundingClientRect();
      return node.contains(document.elementFromPoint(box.x+box.width/2,box.y+box.height/2));
    })`));
    assert.equal(await paneWidth(), 362);
    assert.ok(await run('document.activeElement.closest("#parameter-pane[data-floating]") !== null'));
    await measure();
    assert.equal(
      await run(
        'document.querySelector(".parameter-scroll").scrollWidth <= document.querySelector(".parameter-scroll").clientWidth',
      ),
      true,
    );
    await press("Escape");
    await delay(270);
    assert.equal(await paneWidth(), 0);
    item("sidebar").click();
    await delay(320);
    assert.ok(await run('document.querySelector(".workspace-main").getBoundingClientRect().left > 190'));
    await measure();
    wc.setZoomFactor(1);
    win.setSize(1120, 700);
    await delay(400);
    assert.equal(await paneWidth(), 362);
    // Capture a frame during each transition, including under a live change
    // of system preference. Geometry at rest is checked separately.
    wc.debugger.attach();
    const motionPreference = value => wc.debugger.sendCommand("Emulation.setEmulatedMedia", {
      features: [{name: "prefers-reduced-motion", value}]
    });
    await motionPreference("no-preference");
    const trackPanels = () => run(`{
      window.panelFrames = [];
      const pane = document.querySelector("#parameter-pane");
      const sidebar = document.querySelector(".workspace-sidebar");
      const main = document.querySelector(".workspace-main");
      const sample = () => {
        const box = main.getBoundingClientRect();
        window.panelFrames.push([box.left, sidebar.getBoundingClientRect().right,
          innerWidth - box.right, pane.getBoundingClientRect().left - box.right]);
        if (window.panelFrames.length < 30) window.nextFrame = requestAnimationFrame(sample);
      };
      sample();
    }`);
    const frames = async kind => {
      await delay(310);
      const list = await run("cancelAnimationFrame(window.nextFrame); window.panelFrames");
      console.log("motion",kind,JSON.stringify(list.map(f=>f.map(Math.round))));
      return list;
    };
    for (const hidden of [true, false]) {
      await trackPanels();
      item("inspector").click();
      const samples = await frames("inspector");
      assert.ok(samples.some(([, , size, gap]) => size > 1 && size < 361 && Math.abs(gap) < 2));
      assert.equal(await paneWidth(), hidden ? 0 : 362);
      assert.equal(await run('document.querySelector("#parameter-pane").inert'), hidden);
    }
    item("inspector").click();
    await delay(65);
    item("inspector").click();
    await delay(300);
    assert.equal(await paneWidth(), 362);
    await motionPreference("reduce");
    for (const hidden of [true,false]) {
      item("inspector").click();
      await delay(70);
      assert.equal(await paneWidth(), hidden ? 0 : 362);
      assert.equal(await run('document.querySelector("#parameter-pane").getAnimations().length'), 0);
    }
    item("find").click();
    await delay(80);
    assert.ok(await run('document.activeElement.type === "search" && !document.querySelector(".row-filter").getAnimations().length'));
    await press("Escape");
    await motionPreference("no-preference");
    console.log("resize and inspector passed");
    const theme = () => run("document.documentElement.dataset.theme");
    assert.equal(await theme(), "light");
    nativeTheme.themeSource = "dark";
    for (let attempt = 0; attempt < 30 && (await theme()) !== "dark"; attempt++) {
      wc.invalidate();
      await delay(100);
    }
    assert.equal(await theme(), "dark");
    assert.equal(item("preview").enabled, false);
    assert.equal(item("results").enabled, false);
    assert.equal(item("sidebar").enabled, true);
    await run(
      `document.querySelector(".workspace-sidebar [aria-current]").focus(); document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowDown",bubbles:true,cancelable:true}))`,
    );
    assert.equal(await run("document.activeElement.innerText"), "Settings");
    const sidebarKey = (key) =>
      run(
        `document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:"${key}",bubbles:true,cancelable:true}))`,
      );
    await sidebarKey("Home");
    assert.equal(await run("document.activeElement.innerText"), "Home");
    await sidebarKey("End");
    assert.equal(await run("document.activeElement.innerText"), "Settings");
    await trackPanels();
    item("sidebar").click();
    const slide = await frames("sidebar");
    assert.ok(slide.some(([x]) => x > 2 && x < 201));
    assert.ok(slide.every(([x,right]) => Math.abs(x-right) < 3));
    assert.equal(await run('!!document.activeElement.closest(".workspace-sidebar")'), false);
    assert.equal(item("sidebar").label, "Show Sidebar");
    item("sidebar").click();
    await delay(300);
    assert.equal(await run('document.querySelector(".workspace-main").getBoundingClientRect().left'), 202);
    wc.debugger.detach();
    item("settings").click();
    await shot("settings");
    await checkButton("settings", ".preferences button", false);
    assert.equal(await run('document.querySelectorAll(".preferences input[type=radio]").length'), 3);
    assert.equal(await run('document.querySelectorAll(".preferences button").length'), 1);
    assert.equal(await run('document.querySelector(".preferences button").innerText'), "Manage Projects…");
    assert.ok(await run('!document.querySelector(".screen-status,.runtime-details")'));
    assert.ok(await run('!/R connected|R disconnected|Runtime|modules|platform|connection/i.test(document.querySelector(".preferences").innerText)'));
    await run('document.querySelector("input[value=light]").click()');
    await delay(180);
    assert.equal(await theme(), "light");
    await shot("settings-light");
    await run('document.querySelector("input[value=system]").click()');
    await delay(180);
    if (process.platform === "win32") {
      assert.equal(nativeTheme.themeSource, "system");
      assert.equal(await theme(), nativeTheme.shouldUseDarkColors ? "dark" : "light");
      nativeTheme.themeSource = "dark";
      await delay(180);
    }
    assert.equal(await theme(), "dark");
    console.log("appearance passed");
    await run('document.querySelector(".preferences button").click()');
    await shot("library");
    assert.equal(item("settings").enabled, false);
    assert.equal(await run('!!document.querySelector("dialog[open]")'), true);
    console.log("menu passed");
    const waitForDismissal = async () => {
      for (let i = 0; i < 40; i++) {
        if (await run('!document.querySelector("dialog")')) return;
        await delay(25);
      }
      assert.fail("Dialog did not finish closing");
    };
    const cancel = async () => {
      await run('document.querySelector("dialog[open]").requestClose()');
      await delay(45);
      if (await run('!matchMedia("(prefers-reduced-motion: reduce)").matches')) {
        assert.ok(await run('!!document.querySelector("dialog[open][inert]")'));
      }
      await waitForDismissal();
    };
    const click = async (selector) => {
      await run(`document.querySelector(${JSON.stringify(selector)}).click()`);
      await delay(process.platform === "win32" ? 380 : 180);
    };
    if (process.platform === "win32") {
      const pos = await run(`(()=>{const btn=[...document.querySelectorAll(".project-list-actions button")].find(b=>b.innerText.includes("Remove"));const rect=btn.getBoundingClientRect();return {x:Math.round(rect.left+rect.width/2),y:Math.round(rect.top+rect.height/2)}})()`);
      wc.sendInputEvent({type:"mouseDown", ...pos, button:"left", clickCount:1});
      wc.sendInputEvent({type:"mouseUp", ...pos, button:"left", clickCount:1});
      await delay(350);
      console.log("Removal dialog",await run('document.querySelector("dialog")?.innerText'));
    } else await click(".project-list-actions button:last-child");
    assert.equal(await run('!!document.querySelector(".project-removal")'), true);
    await run(
      'document.querySelector("dialog").dispatchEvent(new KeyboardEvent("keydown",{key:"Escape",bubbles:true,cancelable:true}))',
    );
    await delay(180);
    assert.equal(await run('!!document.querySelector(".project-removal")'), false);
    assert.equal(await run('document.activeElement.matches(".project-list-actions button:last-child")'), true);
    await cancel();
    await delay(80);
    assert.ok(await run('document.activeElement.matches(".preferences button")'));
    wc.debugger.attach();
    await motionPreference("reduce");
    item("library").click();
    await delay(180);
    assert.ok(await run('!!document.querySelector("dialog[open]")'));
    await run('document.querySelector("dialog[open]").requestClose()');
    await waitForDismissal();
    assert.ok(await run('!document.querySelector("dialog[open]")'));
    wc.debugger.detach();
    extra = { ...project, id: "extra", name: "Second folder" };
    item("library").click();
    await delay(350);
    await click('.project-outline [role=treeitem]:last-child');
    await click(".project-list-actions button:last-child");
    await shot("remove-project");
    denyRemoval = true;
    await click(".project-library-modal .lg-modal-footer [data-destructive]");
    assert.ok(await run('document.querySelector("dialog").innerText.includes("Couldn’t remove")'));
    denyRemoval = false;
    await click(".project-library-modal .lg-modal-footer [data-destructive]");
    assert.equal(await run('document.querySelectorAll(".project-outline [role=treeitem]").length'), 1);
    assert.ok(await run('document.activeElement.matches("[role=treeitem]")'));
    fail = true;
    await click(".project-library-modal .lg-modal-footer > button:last-child");
    assert.ok(await run('document.activeElement.matches("[role=treeitem][aria-selected=true]")'));
    assert.equal(
      await run('document.querySelector("dialog").innerText.includes("Unavailable folder")'),
      true,
    );
    assert.equal(
      await run('document.querySelector("dialog").innerText.includes("invoking remote method")'),
      false,
    );
    await cancel();
    assert.equal(await run('!!document.querySelector("dialog[open]")'), false);
    empty = true;
    await win.loadFile(path.resolve("dist/index.html"));
    await shot("welcome");
    await checkButton("welcome", ".project-welcome button[data-variant=filled]", true);
    await checkButton("manage", ".project-welcome button:first-child", false);
    assert.equal(item("home").enabled, false);
    assert.equal(item("analysis").enabled, false);
    item("library").click();
    await delay(300);
    await click(".project-list-actions button:first-child");
    await delay(250);
    assert.equal(await run('!!document.querySelector("dialog[open]")'), false);
    assert.equal(await run('!!document.querySelector(".project-welcome")'), true);
    item("settings").click();
    await delay(350);
    assert.equal(await run('!!document.querySelector(".preferences")'), true);
    assert.equal(await run('!!document.querySelector(".workspace-sidebar")'), false);
    assert.equal(item("sidebar").enabled, false);
    assert.equal(item("home").label, "Back to Welcome");
    if (process.env.ATOP_DISABLE_NATIVE_TOOLBAR === "1") await click('[aria-label="Back to Welcome"]');
    else item("home").click();
    await delay(300);
    assert.equal(await run('!!document.querySelector(".project-welcome")'), true);
    await click(".project-welcome button[data-variant=filled]");
    assert.equal(await run('!!document.querySelector("dialog[open]")'), false);
    chosen = "/Demo/New project";
    await run("document.activeElement.blur()");
    await press("Enter");
    await delay(230);
    await shot("chooser");
    await checkButton("confirm", "dialog[open] button[type=submit]", true);
    assert.equal(await run('document.activeElement.matches("dialog input")'), true);
    await cancel();
    assert.equal(
      await run(
        'document.activeElement === document.querySelector(".project-welcome button[data-variant=filled]")',
      ),
      true,
    );
    await click(".project-welcome button[data-variant=filled]");
    assert.ok(await run('document.querySelector("dialog").innerText.includes("already contains files")'));
    chosen = null;
    await click(".project-folder-field button");
    assert.equal(
      await run('document.querySelector(".project-folder-path").textContent'),
      "/Demo/New project",
    );
    chosen = "/Unavailable";
    await click(".project-folder-field button");
    assert.equal(await run('!!document.querySelector("dialog button[type=submit]")'), false);
    assert.ok(await run('document.querySelector("dialog").innerText.includes("Folder no longer available")'));
    await inspectControls("folder-error");
    fail = false;
    chosen = project.workspacePath;
    await click("dialog button[data-variant=filled]");
    assert.equal(await run("document.activeElement.innerText"), "Open Project");
    await click("dialog button[type=submit]");
    assert.equal(created.expectedProjectId, project.id);
    assert.equal(created.folderPath, project.workspacePath);
    await waitForDismissal();
    await delay(60);
    assert.equal(item("analysis").enabled, true);
    item("folder").click();
    await delay(300);
    chosen = "/Demo/New project";
    await click(".project-folder-field button");
    await wc.insertText("  Test project  ");
    await click("dialog button[type=submit]");
    await waitForDismissal();
    assert.deepEqual(created, { expectedProjectId: null, name: "Test project", folderPath: chosen });
    console.log("dialog recovery, create, open, change and remove passed");
    empty = false;
    saved = true;
    fail = false;
    project.name = "Demo " + "Long project name ".repeat(10);
    await win.loadFile(path.resolve("dist/index.html"));
    await shot("results");
    await run(
      `{const select=document.querySelector(".result-picker select");select.value="filtered";select.dispatchEvent(new Event("change",{bubbles:true}))}`,
    );
    await delay(250);
    assert.ok(await run('!!document.querySelector(".empty-table") && !document.querySelector(".find-rows")'));
    assert.equal(item("find").enabled, false);
    await inspectControls("empty-table");
    await run(
      `{const select=document.querySelector(".result-picker select");select.value="genes";select.dispatchEvent(new Event("change",{bubbles:true}))}`,
    );
    await delay(250);
    assert.equal(item("find").enabled, true);
    assert.equal(await run('document.querySelector(".table-pagination select").value'), "10");
    assert.equal(
      await run(
        'document.querySelector(".result-picker").getBoundingClientRect().left >= document.querySelector(".workspace-sidebar").getBoundingClientRect().right',
      ),
      true,
    );
    assert.equal(await run('!!document.querySelector("#parameter-pane")'), false);
    await run(
      `{const list=document.querySelector(".result-picker select");list.value="sgrna";list.dispatchEvent(new Event("change",{bubbles:true}))}`,
    );
    await delay(200);
    assert.equal(await run('document.querySelector("table").getAttribute("aria-label")'), "sgRNA data");
    await run('document.querySelector(".data-table-wrap").scrollTop=1e8');
    await pageSize(100);
    await jump(1000);
    await shot("last-page");
    assert.equal(await run('document.querySelector("td").innerText'), "Item 99900");
    assert.equal((await measure()).rows, 100);
    await pageSize(0);
    await run('document.querySelector(".data-table-wrap").scrollTop=1e8');
    await shot("large");
    const big = await measure();
    assert.ok(big.rows < 150);
    assert.equal(await run('document.querySelector("tbody tr:last-child td").innerText'), "Item 99999");
    assert.ok(Math.abs(big.end - big.inner) <= 2);
    item("home").click();
    await shot("home");
    await click(".project-list button:nth-child(2)");
    await shot("pathway-form");
    assert.equal(await run('!!document.querySelector(".gsea-form")'), true);
    await click(".gsea-form .parameter-disclosure button[aria-expanded]");
    await inspectControls("pathway-options");
    await exerciseFields("options");
    assert.ok(await inspectorFits(), "Status must not widen the inspector");
    item("home").click();
    await delay(180);
    await click(".project-list button:first-child");
    assert.equal(await run('!!document.querySelector(".import-view")'), true);
    item("results").click();
    await delay(220);
    assert.equal(item("results").enabled, true);
    if (process.env.ATOP_DISABLE_NATIVE_TOOLBAR !== "1") {
      assert.equal(win.atopToolbarItems, 5);
      assert.equal(await run('document.documentElement.classList.contains("appkit-toolbar")'), true);
      assert.equal(await run('!!document.querySelector(".product-titlebar")'), false);
    } else
      assert.equal(
        await run(
          'document.querySelector(".product-titlebar").scrollWidth <= document.querySelector(".product-titlebar").clientWidth',
        ),
        true,
      );
    project.analyses = [
      { id: "sample", runNumber: 2, name: "Sample", geneRows: 31, completedAt: project.updatedAt, gseaRuns: [
        { id: "subset", runNumber: 2, name: "Subset", pathwayRows: 8, completedAt: project.updatedAt },
        { id: "other", runNumber: 1, name: "Subset", pathwayRows: 14, completedAt: project.updatedAt },
      ] },
      { id: "initial", runNumber: 1, name: "Sample", geneRows: null, gseaRuns: [] },
    ];
    const selectedLevel = () => run('document.querySelector(".project-outline [aria-selected=true]").ariaLevel');
    for (const withChild of [false, true]) {
      item("library").click();
      await delay(450);
      await click('.project-outline [aria-level="1"]');
      assert.equal(await selectedLevel(), "1");
      await press("ArrowRight");
      assert.equal(await selectedLevel(), "2");
      if (withChild) {
        assert.equal(await run('document.activeElement.ariaExpanded'), "true");
        await press("ArrowRight");
        assert.equal(await selectedLevel(), "3");
        await shot("project-history");
        const detail = () => run('document.querySelector(".outline-detail").textContent');
        assert.match(await detail(), /ATOP 2 .*GSEA 2 .*8 rows/);
        await press("ArrowDown");
        assert.match(await detail(), /ATOP 2 .*GSEA 1 .*14 rows/);
        await press("End");
        assert.equal(await selectedLevel(), "2");
        assert.doesNotMatch(await detail(), /rows/);
        await press("Home");
        assert.equal(await selectedLevel(), "1");
        await press("ArrowDown");
        await press("ArrowDown");
        assert.equal(await selectedLevel(), "3");
        await press("ArrowLeft");
        assert.equal(await selectedLevel(), "2");
        await press("ArrowLeft");
        assert.equal(await run('document.activeElement.ariaExpanded'), "false");
        await click('.project-outline [aria-level="2"] .outline-toggle');
        await click('.project-outline [aria-level="3"]');
        await click(".project-library-modal .lg-modal-footer > button:last-child");
      } else {
        await press("ArrowRight");
        assert.equal(await run('document.activeElement.ariaExpanded'), "true");
        await press("Enter");
      }
      await delay(400);
      assert.deepEqual(lastSelection, withChild ? {analysisId:"sample",gseaId:"subset"} : {analysisId:"sample"});
      assert.ok(await run('!document.querySelector("dialog[open]")'));
    }
    item("gseaResults").click();
    assert.equal(await run('document.querySelectorAll(".workspace-sidebar [data-current-run]").length'), 2);
    await click(".workspace-sidebar .lg-sidebar-menu-disclosure");
    assert.ok(await run('!!document.querySelector(".workspace-sidebar [data-lg-collapsed]")'));
    await click(".workspace-sidebar .lg-sidebar-menu-disclosure");
    await click('.workspace-sidebar button[aria-label^="GSEA 1"]');
    assert.deepEqual(lastSelection, { analysisId: "sample", gseaId: "other" });
    item("home").click();
    await delay(300);
    await click(".home-analysis summary");
    await run('document.querySelector(".home-analysis details").scrollIntoView({block:"center"})');
    await shot("archive-tree");
    await click(".home-analysis details button");
    assert.deepEqual(lastSelection, { analysisId: "sample", gseaId: "subset" });
    console.log("archive disclosure, sidebar and home run selection passed");
    await shot("pathways");
    await measure();
    await run(
      `{const list=document.querySelector(".result-picker select");list.value="negative";list.dispatchEvent(new Event("change",{bubbles:true}))}`,
    );
    await delay(150);
    assert.equal(
      await run('document.querySelector("table").getAttribute("aria-label")'),
      "Negative pathways",
    );
    item("visualize").click();
    await shot("figure");
    assert.ok(await inspectorFits(), "Preview error must not widen the inspector");
    assert.equal(await run('!!document.querySelector(".preview-failure button")'), true);
    previewFails = false;
    await click(".preview-failure button");
    assert.equal(await run('document.querySelector(".image-preview img").alt'), "Example Figure");
    await click(".artifact-action-bar button");
    assert.equal(await run('!!document.querySelector(".export-confirmation")'), false);
    exportMode = "error";
    await click(".artifact-action-bar button");
    assert.equal(
      await run(
        'document.querySelector(".figure-output [role=alert]").innerText.includes("Folder unavailable")',
      ),
      true,
    );
    exportMode = "success";
    await click(".artifact-action-bar button");
    assert.equal(
      await run('document.querySelector(".export-confirmation").innerText.includes("/Demo/Exports/")'),
      true,
    );
    assert.equal(await run('!!document.querySelector(".figure-output [role=alert]")'), false);
    await shot("export");
    await checkButton("export", ".artifact-action-bar button", false);
    console.log("preview recovery and export cancel, failure, success passed");
    assert.equal(item("preview").enabled, true);
    assert.equal(item("preview").label, "Hide Figure Preview");
    item("preview").click();
    await delay(250);
    assert.equal(await run('!!document.querySelector(".output-empty button")'), true);
    await click(".output-empty button");
    assert.equal(await run('!!document.querySelector(".figure-output")'), true);
    const switchType = async (value) => {
      await run(`{const select=document.querySelector(".visualization-view select");
        select.value=${JSON.stringify(value)};
        select.dispatchEvent(new Event("change",{bubbles:true}))}`);
      await delay(260);
      assert.equal(await run('document.querySelector(".visualization-view select").value'), value);
      await inspectControls(value);
      await exerciseFields(value);
    };
    await click(".color-field button");
    const pickerFits = async () => {
      const visible = await run(`(()=>{
        const dialog=document.querySelector('[role="dialog"]:has([role=slider])');
        if (!dialog) return false;
        const rect=dialog.getBoundingClientRect();
        const style=getComputedStyle(dialog);
        if ([style.overflowX,style.overflowY].includes("auto") && dialog.scrollWidth>dialog.clientWidth) return false;
        return rect.left>=0 && rect.top>=0 && rect.right<=innerWidth && rect.bottom<=innerHeight &&
          Array.from(dialog.querySelectorAll("input,[role=slider]")).every(el=>{
            const r=el.getBoundingClientRect();
            return r.bottom<=rect.bottom && r.top>=rect.top && r.left>=rect.left && r.right<=rect.right;
          });
      })()`);
      assert.ok(visible, "All color controls must fit");
    };
    await shot("color-popover");
    await pickerFits();
    const hex = 'input[aria-label$="hexadecimal value"]';
    assert.ok(await run('!!document.querySelector(`input[aria-label$="hexadecimal value"]`)'));
    await replaceText(hex, "123456");
    await press("Enter");
    await press("Escape");
    await delay(250);
    assert.ok(await run('document.querySelector(".color-field button").textContent.includes("123456")'));
    assert.ok(await run('document.activeElement.matches(".color-field button")'));
    await replaceText(".token-field input", "Group 17");
    await press("Enter");
    await press("Escape");
    assert.ok(await run('document.querySelector(".field-token").innerText.includes("Group 17")'));
    await click("[data-multi-select-remove]");
    await delay(260);
    await press("Escape");
    assert.ok(await run('!document.querySelector(".field-token")'));
    await switchType("gene_ranking");
    await switchType("gene_volcano");
    await run('document.querySelector(".parameter-scroll").scrollTop=500');
    const scrollPosition = () => run('document.querySelector(".parameter-scroll").scrollTop');
    const previousPosition = await scrollPosition();
    assert.ok(previousPosition > 0);
    item("inspector").click();
    await delay(180);
    item("inspector").click();
    await delay(180);
    assert.equal(await scrollPosition(), previousPosition);
    item("inspector").click();
    await delay(180);
    await click('[aria-label="sgRNA plots"]');
    assert.equal(await run('document.querySelector("#parameter-pane").hidden'), false);
    assert.equal(await run('document.querySelector(".parameter-scroll").scrollTop'), 0);
    await inspectControls("sgrna-plot");
    await exerciseFields("single-selector");
    await replaceText(".search-field input", "Group 17");
    await press("Enter");
    await delay(200);
    assert.equal(await run('document.querySelector(".search-field input").value'), "Group 17");
    assert.ok(await run('document.querySelector(".reference-primary-action button").disabled'));
    await click('[aria-label="Pathway plots"]');
    await switchType("gsea_running");
    await switchType("gsea_lollipop");
    await click('[aria-label="Gene plots"]');
    assert.equal(await run('document.querySelector(".visualization-view select").value'), "gene_volcano");
    // The inspector was explicitly hidden for Gene plots before navigating away.
    assert.equal(await run('document.querySelector("#parameter-pane").hidden'), true);
    item("inspector").click();
    await delay(300);
    assert.equal(await run('document.querySelector("#parameter-pane").hidden'), false);
    wc.debugger.attach();
    await wc.debugger.sendCommand("Emulation.setEmulatedMedia", {
      features: [
        { name: "prefers-reduced-motion", value: "reduce" },
        { name: "prefers-reduced-transparency", value: "reduce" },
        { name: "prefers-contrast", value: "more" },
      ],
    });
    wc.setZoomFactor(1.5);
    await shot("accessibility");
    await run('document.querySelector(".color-field button").scrollIntoView({block:"center"})');
    await click(".color-field button");
    await shot("zoom-color");
    await pickerFits();
    await press("Escape");
    assert.equal(
      await run('getComputedStyle(document.querySelector(".workspace-sidebar")).backdropFilter'),
      "none",
    );
    assert.equal(
      await run('getComputedStyle(document.querySelector(".product-surface")).flexDirection'),
      "row",
    );
    wc.debugger.detach();
    wc.setZoomFactor(1);
    ready = true;
    await win.loadFile(path.resolve("dist/index.html"));
    await delay(950);
    item("gsea").click();
    await delay(400);
    await click(".gsea-form .file-picker button");
    await replaceText(".gsea-form input[maxlength='120']", "Comparison 2");
    await shot("archive-name");
    await checkFailure(".gsea-form .run-action button", "secondary");
    item("visualize").click();
    await delay(350);
    await run('document.querySelector(".parameter-scroll").scrollTop=1e8');
    await shot("figure-actions");
    assert.ok(await run('!document.body.innerText.includes("GSEA failed.")'));
    await checkButton("create", ".reference-primary-action button", true);
    await checkFailure(".reference-primary-action button", "figure");
    await click('[aria-label="sgRNA plots"]');
    await replaceText(".search-field input", "Group 17");
    await press("Enter");
    await delay(250);
    const dash = '.visualization-settings-grid select:has(option[value="decrease"])';
    const numbers = '.visualization-settings-grid [role=checkbox]';
    assert.equal(await run(`document.querySelector('${dash}').value`), "none");
    assert.equal(await run(`document.querySelector('${numbers}').ariaChecked`), "false");
    await click(numbers);
    for (const direction of ["increase", "decrease"]) {
      await run(`{const field=document.querySelector('${dash}'); field.value="${direction}";
        field.dispatchEvent(new Event("change",{bubbles:true}))}`);
      await delay(100);
      if (direction === "increase") await shot("paired-options");
      await checkFailure(".reference-primary-action button", "paired-" + direction);
      assert.equal(lastPlot.plotType, "sgrna_paired");
      assert.equal(lastPlot.showSgrnaNumbers, true);
      assert.equal(lastPlot.pairedDashDirection, direction);
    }
    console.log("paired numbering and both dashed line directions passed");
    item("new").click();
    await delay(350);
    assert.ok(await run('!!document.querySelector(".import-view")'));
    await click(".import-view button");
    await delay(300);
    assert.ok(await run('!!document.querySelector(".input-preview")'));
    console.log("busy and error recovery passed");
    const { events } = require("../electron/ipc/channels.json");
    for (const accent of ["ffcc00","8239ba"]) {
      wc.send(events.appearance, {accent,native:!!win.atopToolbarItems,transparent:false});
      await delay(220);
      await checkButton("accent-"+accent, ".run-action button", true);
      assert.deepEqual(buttonAudit["accent-"+accent].bg,accent.match(/../g).map(hex=>parseInt(hex,16)));
    }
    for (const [name, controls] of Object.entries(accessibility)) {
      assert.ok(controls.length > 0, "Missing controls in " + name);
      assert.deepEqual(
        controls.filter(([, label]) => !label.trim()),
        [],
        "Unnamed controls in " + name,
      );
    }
    console.log("results, figure, zoom and accessibility passed");
    const normal = win.getNormalBounds();
    app.on("window-all-closed", () => {});
    win.close();
    await delay(300);
    const next = require("../electron/main/window-manager.cjs").createMainWindow({
      BrowserWindow,
      app,
      preload: path.resolve("dist/preload.cjs"),
    });
    assert.equal(next.getNormalBounds().width, normal.width);
    assert.equal(next.getNormalBounds().height, normal.height);
    next.destroy();
    console.log("window restoration passed");
  })
  .then(
    () => app.exit(0),
    (err) => {
      console.error(err);
      app.exit(1);
    },
  );
