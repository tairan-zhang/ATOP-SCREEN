# 在 Mac 上安装 ATOP-SCREEN

1. 在苹果菜单的「关于本机」中查看芯片和 macOS 版本。此安装包适用于运行 macOS 14 或更高版本的 Apple 芯片（M 系列）Mac。
2. [下载 macOS 安装包](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.5/ATOP-SCREEN-0.1.5-macos-arm64.dmg)，双击打开，将 **ATOP SCREEN** 拖入同一窗口的 **Applications（应用程序）**。
3. 推出磁盘映像，从「应用程序」打开 **ATOP SCREEN**。应用已内置 R、分析所需的 R 包、C++ 置换引擎、MAGeCK 和 Python。下载输入数据后即可离线分析。

## 首次打开

公开版 **v0.1.5** 使用临时签名，未经 Apple 公证。只有在信任来源并核对文件后才继续。请从[同一发布页](https://github.com/tairan-zhang/ATOP-SCREEN/releases/tag/v0.1.5)下载 DMG 和[对应的 SHA-256 文件](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.5/ATOP-SCREEN-0.1.5-macos-arm64.dmg.sha256)。如果 DMG 保存在“下载”文件夹，可以在终端运行以下命令核对文件。

```sh
shasum -a 256 "$HOME/Downloads/ATOP-SCREEN-0.1.5-macos-arm64.dmg"
```

输出开头的 64 个字符应与校验文件一致。本版的 SHA-256 为 `39f35eedb183e0c24c4914850413192abf92543688331b50cc7d92ee04d70553`。校验值一致只能确认文件内容一致。

1. 先从“应用程序”打开一次。如果系统提示无法验证开发者，先关闭该提示。
2. 确认信任这份已核对的安装包后，进入苹果菜单 → 系统设置 → 隐私与安全性，向下滚动到“安全性”。找到 **ATOP SCREEN** 对应的提示，点击“仍要打开”。
3. 根据系统提示验证身份并确认“打开”。以后从“应用程序”正常启动。

看不到按钮时，重新打开一次“应用程序”里的副本，再回到上述页面。受管理的 Mac 请联系管理员。保留系统安全设置。如果校验值不同、系统报告应用损坏或检测到恶意软件，请停止打开并核查来源。[Apple 官方说明](https://support.apple.com/zh-cn/102445)

## 跑通一个示例

1. [保存示例计数表](https://raw.githubusercontent.com/tairan-zhang/ATOP-SCREEN/v0.1.5/packaging/container/example-counts.tsv)，文件名为 `example-counts.tsv`。
2. 选择项目文件夹，点击 **Create Project**。在 **Screen analysis → Analysis setup** 点击 **Choose data file** 导入计数表。将 sgRNA 和基因标识列分别设为 `guide` 和 `gene`。
3. 将 **LFC comparison** 设为 **Shared baseline**。终点选择 `E1`、`E2`、`E3`，起始样本选择 `T0`。如需同时运行 MAGeCK，勾选 **Run MAGeCK RRA**。
4. 点击 **Start analysis**。完成后，在 **Screen analysis → Results** 查看向导和基因结果，在 **Visualization** 绘图并导出 SVG、PNG 或 PDF。

导入自己的数据时，请使用唯一的 sgRNA 标识和非负整数读数。通路分析的 GMT 文件须使用与目标基因列一致的标识。[分析设计与复现说明](REPRODUCIBILITY.zh-CN.md)
