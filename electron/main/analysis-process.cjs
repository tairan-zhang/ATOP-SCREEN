const { events } = require("../ipc/channels.json");
const childProcess = require("node:child_process");
const readline = require("node:readline");
const { createWorkerLaunch } = require("./runtime-launcher.cjs");

const workerStartupTimeoutMs = 30_000;
const workerDrainTimeoutMs = 1_000;
const workerTerminationGraceMs = 1_000;
const workerShutdownTimeoutMs = workerTerminationGraceMs + 1_000;
const isolateWorkerGroup = process.platform === "darwin";

function workerExitError(code, signal) {
  const reason = signal ? `signal ${signal}` : `code ${code}`;
  return new Error(`Analysis worker exited with ${reason}`);
}

function decodeWorkerMessage(line) {
  let message;
  try { message = JSON.parse(line); }
  catch { return null; }
  if (!message || typeof message !== "object" || Array.isArray(message)) return null;

  if (message.event === "ready" && (message.status === undefined || message.status === "ready")) return message;
  const hasId = typeof message.id === "string" && message.id.length > 0;
  if (!hasId) return null;
  if (message.event === "progress" && typeof message.message === "string" && !Object.hasOwn(message, "ok")) return message;
  if (Object.hasOwn(message, "event")) return null;
  if (message.ok === true && Object.hasOwn(message, "result")) return message;
  if (message.ok === false && typeof message.error === "string") return message;
  return null;
}

function createAnalysisProcess({ app, artifactStore, getWindow }) {
  const ownedSessions = new Set();
  let activeSession;
  let shutdown;
  let requestCounter = 0;

  function publishProgress(session, event) {
    const request = session.inFlight;
    if (activeSession !== session || !request || request.id !== event.id) return;
    const token = request.progressToken;
    if (!token || typeof event.message !== "string") return;
    const window = getWindow();
    if (window && !window.isDestroyed()) {
      window.webContents.send(events.analysisProgress, { event: "progress", progressToken: token, message: event.message });
    }
  }

  function settleRequests(session, error) {
    if (session.requestsSettled) return;
    session.requestsSettled = true;
    if (activeSession === session) activeSession = undefined;
    clearTimeout(session.startupTimer);
    clearTimeout(session.drainTimer);
    session.stdout.close();
    session.stderr.close();
    for (const request of session.queue) request.reject(error);
    session.discardOutput = session.inFlight?.discardOutput;
    session.inFlight?.reject(error);
    session.queue.length = 0;
    session.inFlight = null;
  }

  function signalWorkerGroup(child, signal) {
    if (!isolateWorkerGroup || !child.pid) return false;
    try {
      process.kill(-child.pid, signal);
      return true;
    } catch (error) {
      if (error.code === "ESRCH") return true;
      process.stderr.write(`[ATOP worker] Could not terminate analysis process group: ${error.message}\n`);
      return false;
    }
  }

  function signalWorker(session, signal) {
    if (process.platform === "win32" && session.child.pid && !session.exitError) {
      // Rscript may have spawned Rterm, Python and the native helper.
      const taskkill = require("node:path").join(process.env.SystemRoot, "System32", "taskkill.exe");
      const result = childProcess.spawnSync(taskkill, ["/PID", String(session.child.pid), "/T", "/F"],
        { windowsHide: true, timeout: 1500, stdio: "ignore" });
      if (result.status === 0) return;
    }
    if (!signalWorkerGroup(session.child, signal) && !session.exitError) session.child.kill(signal);
  }

  function beginTermination(session) {
    if (session.forceTimer !== undefined) return;
    session.forceTimer = setTimeout(() => {
      session.forceTimer = null;
      signalWorker(session, "SIGKILL");
    }, workerTerminationGraceMs).unref();
    signalWorker(session, "SIGTERM");
  }

  function terminate(session, error) {
    settleRequests(session, error);
    beginTermination(session);
  }

  function drainSession(session, error) {
    if (session.requestsSettled || session.drainTimer) return;
    if (activeSession === session) activeSession = undefined;
    clearTimeout(session.startupTimer);
    // Preserve buffered replies without letting a lingering pipe block the UI.
    session.drainTimer = setTimeout(() => {
      if (session.exitError) settleRequests(session, session.exitError);
      else terminate(session, error);
    }, workerDrainTimeoutMs).unref();
  }

  function sendNext(session) {
    if (activeSession !== session || !session.ready || session.inFlight || !session.child.stdin.writable) return;
    while (session.queue.length) {
      const request = session.queue.shift();
      let line;
      try {
        const { payload, discardOutput } = artifactStore.prepareRequest(request.id, request.payload);
        request.discardOutput = discardOutput;
        line = `${JSON.stringify(payload)}\n`;
      } catch (error) {
        request.discardOutput?.();
        request.reject(error);
        continue;
      }
      session.inFlight = request;
      try { session.child.stdin.write(line); }
      catch (error) { terminate(session, error); }
      return;
    }
  }

  function handleReply(session, line) {
    if (session.requestsSettled || !line.trim()) return;
    const message = decodeWorkerMessage(line);
    if (!message || (session.ready && message.event === "ready")) {
      if (session.exitError) settleRequests(session, session.exitError);
      else terminate(session, new Error("Analysis worker returned an invalid response"));
      return;
    }
    if (message.event === "ready") {
      clearTimeout(session.startupTimer);
      session.ready = true;
      sendNext(session);
      return;
    }
    if (message.event === "progress") {
      publishProgress(session, message);
      return;
    }
    const request = session.inFlight;
    if (!request || message.id !== request.id) return;
    session.inFlight = null;
    if (message.ok === true) request.resolve(message.result);
    else {
      request.discardOutput?.();
      request.reject(new Error(message.error || "Analysis request failed"));
    }
    sendNext(session);
  }

  function getOrStartSession() {
    if (shutdown) throw new Error("Analysis worker stopped");
    if (activeSession) return activeSession;
    const launch = createWorkerLaunch(app);
    const child = childProcess.spawn(launch.command, launch.args, {
      ...launch.options,
      // An independent process group includes R's subprocesses during cancellation.
      detached: isolateWorkerGroup,
      stdio: ["pipe", "pipe", "pipe"],
    });
    child.stdin.setDefaultEncoding("utf8");
    const session = {
      child,
      stdout: readline.createInterface({ input: child.stdout }),
      stderr: readline.createInterface({ input: child.stderr }),
      queue: [],
      inFlight: null,
      ready: false,
      requestsSettled: false,
    };
    session.startupTimer = setTimeout(() => {
      terminate(session, new Error(`Analysis worker did not start within ${workerStartupTimeoutMs / 1000} seconds`));
    }, workerStartupTimeoutMs).unref();
    activeSession = session;
    session.closed = new Promise(resolve => { session.resolveClosed = resolve; });
    ownedSessions.add(session);

    session.stdout.on("line", (line) => handleReply(session, line));
    session.stdout.on("error", (error) => drainSession(session, error));
    session.stdout.once("close", () => drainSession(session, new Error("The analysis worker's response pipe closed")));
    session.stderr.on("line", (line) => {
      if (!line.trim()) return;
      let event;
      try { event = JSON.parse(line); }
      catch { /* Package and runtime diagnostics are plain text. */ }
      if (event?.event === "progress") publishProgress(session, event);
      else process.stderr.write(`[ATOP worker] ${line}\n`);
    });
    session.stderr.on("error", (error) => process.stderr.write(`[ATOP worker] Diagnostic pipe failed: ${error.message}\n`));
    child.on("error", (error) => settleRequests(session, error));
    child.stdin.on("error", (error) => {
      if (activeSession === session) terminate(session, error);
    });
    child.stdin.once("close", () => drainSession(session, new Error("The analysis worker's request pipe closed")));
    child.once("exit", (code, signal) => {
      session.exitError = workerExitError(code, signal);
      drainSession(session, session.exitError);
      // Descendants may still hold the pipes open after their worker exits.
      if (isolateWorkerGroup) beginTermination(session);
    });
    child.once("close", (code, signal) => {
      settleRequests(session, session.exitError ?? workerExitError(code, signal));
      if (session.forceTimer) {
        clearTimeout(session.forceTimer);
        // Descendants without inherited pipes can outlive the worker's close.
        signalWorkerGroup(child, "SIGKILL");
      }
      ownedSessions.delete(session);
      // A cancelled or crashed request may still write until the session closes.
      session.discardOutput?.();
      session.resolveClosed();
    });
    return session;
  }

  async function requestAnalysis(request) {
    const session = getOrStartSession();
    const id = `request-${++requestCounter}`;
    const { progressToken, ...payload } = request;
    return new Promise((resolve, reject) => {
      session.queue.push({ id, payload, progressToken, resolve, reject });
      sendNext(session);
    });
  }

  function cancelAnalysis(taskId) {
    const session = activeSession;
    if (!session) return false;
    const queuedIndex = session.queue.findIndex((item) => item.id === taskId);
    if (queuedIndex < 0 && session.inFlight?.id !== taskId) return false;
    const error = new Error("Analysis request cancelled");
    if (queuedIndex >= 0) session.queue.splice(queuedIndex, 1)[0].reject(error);
    else terminate(session, error);
    return true;
  }

  function start() {
    getOrStartSession();
  }

  async function waitForClose(sessions) {
    if (!sessions.length) return;
    const closed = Promise.all(sessions.map(session => session.closed));
    let timer;
    const deadline = new Promise(resolve => {
      timer = setTimeout(() => {
        process.stderr.write("[ATOP worker] Timed out waiting for analysis worker shutdown.\n");
        resolve();
      }, workerShutdownTimeoutMs);
    });
    try {
      await Promise.race([closed, deadline]);
    } finally {
      clearTimeout(timer);
    }
  }

  function stop() {
    if (shutdown) return shutdown;
    const sessions = [...ownedSessions];
    const error = new Error("Analysis worker stopped");
    for (const session of sessions) terminate(session, error);
    shutdown = waitForClose(sessions);
    return shutdown;
  }

  return { start, requestAnalysis, cancelAnalysis, stop };
}

module.exports = { createAnalysisProcess };
