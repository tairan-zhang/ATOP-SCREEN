const fs = require("node:fs");
const path = require("node:path");
const { spawnSync } = require("node:child_process");

const projectLockName = ".atop-write.lock";
const lockBusy = 75;
const acquireLock = [
  'open(my $lock, "+<&=3") or die $!;',
  "exit 0 if flock($lock, LOCK_EX | LOCK_NB);",
  `exit ${lockBusy} if $! == EAGAIN || $! == EWOULDBLOCK;`,
  "die $!;",
].join(" ");

function withProjectWriteLock(workspacePath, write) {
  if (process.platform !== "darwin") return write();

  const { O_RDWR, O_CREAT, O_NOFOLLOW } = fs.constants;
  const fd = fs.openSync(path.join(workspacePath, projectLockName), O_RDWR | O_CREAT | O_NOFOLLOW);
  try {
    // The inherited descriptor locks the same open file as the desktop.
    // The kernel releases the lock when the desktop closes its descriptor.
    const result = spawnSync("/usr/bin/perl", [
      "-MFcntl=:flock", "-MErrno=EAGAIN,EWOULDBLOCK", "-e", acquireLock,
    ], { stdio: ["ignore", "ignore", "pipe", fd], encoding: "utf8", timeout: 2_000, env: {} });
    if (result.status === lockBusy) {
      throw new Error("Another ATOP-SCREEN instance is saving this project. Try again when the save finishes.");
    }
    if (result.status !== 0) {
      const detail = result.error?.message || result.stderr?.trim() || result.signal || result.status;
      throw new Error(`Could not lock the ATOP project for writing: ${detail}`);
    }
    return write();
  } finally {
    fs.closeSync(fd);
  }
}

module.exports = { projectLockName, withProjectWriteLock };
