/// <reference types="vite/client" />

import type { AtopDesktopApi } from "@atop-screen/ipc-contracts";

declare global {
  interface Window {
    atop?: AtopDesktopApi;
  }
}

export {};
