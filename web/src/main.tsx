import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { AtopWorkbench } from "./app/AtopWorkbench";
import "../vendor/glisse/styles.css";
import "./styles/workspace.css";

const platform = navigator.platform.toLowerCase();
document.documentElement.classList.add(
  platform.includes("mac")
    ? "desktop-macos"
    : platform.includes("win")
      ? "platform-win"
      : platform.includes("linux")
        ? "platform-linux"
        : "platform-other",
);

document.addEventListener("contextmenu", (event) => event.preventDefault());

const root = document.getElementById("root");
if (!root) throw new Error("ATOP SCREEN root element is missing");

createRoot(root).render(
  <StrictMode>
    <AtopWorkbench />
  </StrictMode>,
);
