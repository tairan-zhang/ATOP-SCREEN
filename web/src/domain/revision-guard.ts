export function createRevisionGuard() {
  let revision = 0;
  function capture() {
    const current = revision;
    return () => current === revision;
  }
  return {
    capture,
    begin() {
      revision += 1;
      return capture();
    },
  };
}
