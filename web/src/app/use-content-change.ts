import { useLayoutEffect, useRef } from "react";

// Keep focus, scroll containers and virtualized rows mounted. Only the new
// contents are painted, so a previous project's data never lingers behind it.
export function useContentChange<T extends HTMLElement>(identity: string) {
  const ref = useRef<T>(null);
  const previous = useRef(identity);
  useLayoutEffect(() => {
    if (identity === previous.current) return;
    previous.current = identity;
    const node = ref.current;
    const reduced = matchMedia("(prefers-reduced-motion: reduce)");
    if (!node || reduced.matches || document.hidden || document.documentElement.hasAttribute("data-atop-resizing")) return;
    const fade = node.animate([{ opacity: 0.68 }, { opacity: 1 }], {
      id: "content-change", duration: 130, easing: "ease-out",
    });
    const cancel = () => fade.cancel();
    reduced.addEventListener("change", cancel);
    return () => {
      reduced.removeEventListener("change", cancel);
      cancel();
    };
  }, [identity]);
  return ref;
}
