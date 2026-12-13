// Local audit of first-party control declarations, static UI copy and menus.
const ts = require("typescript");
const fs = require("node:fs");
const { execFileSync } = require("node:child_process");
const files = execFileSync(
  "git",
  ["ls-files", "web/src", "electron/main/application-menu.cjs", "electron/ipc/files.handlers.cjs"],
  { encoding: "utf8" },
)
  .trim()
  .split("\n")
  .filter((name) => /\.(tsx?|cjs)$/.test(name) && !/\.test\.|\.d\.ts$/.test(name));
const controls = [];
const copy = [];
for (const file of files) {
  const source = ts.createSourceFile(file, fs.readFileSync(file, "utf8"), ts.ScriptTarget.Latest, true);
  const strings = new Set();
  const visit = (node) => {
    const location = () => file + "#" + (source.getLineAndCharacterOfPosition(node.getStart(source)).line + 1);
    if (ts.isJsxSelfClosingElement(node) || ts.isJsxOpeningElement(node)) {
      const tag = node.tagName.getText(source);
      const attrs = node.attributes.properties.filter(ts.isJsxAttribute);
      const read = (key) => attrs.find((a) => a.name.getText(source) === key)?.initializer?.getText(source);
      if (
        /^(button|input|select|summary|Input|Checkbox|.*Button|.*Trigger|.*Field|.*Disclosure|WorkspaceResizeHandle|ComboboxInput|MultiSelectInput|ColorPickerHexInput)$/.test(
          tag,
        ) ||
        read("onClick") ||
        read("onDrop") ||
        read("onKeyDown")
      ) {
        controls.push([
          location(),
          tag,
          read("aria-label") ||
            read("label") ||
            read("title") ||
            read("placeholder") ||
            (ts.isJsxOpeningElement(node)
              ? node.parent.children
                  .filter(ts.isJsxText)
                  .map((c) => c.text.trim())
                  .join(" ")
              : ""),
          read("disabled") || "",
        ]);
      }
    }
    if (ts.isJsxText(node) || ts.isStringLiteralLike(node) || ts.isTemplateExpression(node)) {
      if (
        ts.isJsxAttribute(node.parent) &&
        ![
          "title",
          "hint",
          "label",
          "placeholder",
          "aria-label",
          "alt",
          "searchPlaceholder",
          "emptyMessage",
          "empty",
          "message",
        ].includes(node.parent.name.getText(source))
      )
        return;
      const text = (ts.isTemplateExpression(node) ? node.getText(source) : node.text)
        .trim()
        .replace(/\s+/g, " ");
      if (
        !strings.has(text) &&
        /[a-z]/i.test(text) &&
        (/^[A-Z]/.test(text) ||
          ts.isJsxText(node) ||
          ts.isJsxAttribute(node.parent) ||
          /^(?:`)?[A-Za-z]+ [a-z]+ /.test(text)) &&
        !text.includes("<svg")
      ) {
        copy.push([location(), text]);
        strings.add(text);
      }
    }
    ts.forEachChild(node, visit);
  };
  visit(source);
}
fs.mkdirSync(".cache", { recursive: true });
fs.writeFileSync(".cache/ui-inventory.json", JSON.stringify({ files, controls, copy }, null, 2));
console.log({ files: files.length, controls: controls.length, copy: copy.length });
