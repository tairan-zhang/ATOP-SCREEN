const { analysis } = require("./channels.json");
const { parseAnalysisRequest, readCheckpointIds, validateTaskId } = require("./validation.cjs");

function resolveCheckpoint(values, fileAccess, checkpointErrors) {
  const resolve = fileAccess.artifactFiles();
  const checkpoint = readCheckpointIds(values);
  for (const name of ["analysisStateRds", "gseaStateRds"]) {
    if (!Object.hasOwn(values, name)) continue;
    try {
      checkpoint[name] = values[name] === null ? null : resolve(values[name], { allowMissing: true });
    } catch (error) {
      if (!checkpointErrors) throw error;
      checkpoint[name] = null;
      checkpointErrors[name] = error.message;
    }
  }
  return checkpoint;
}

function registerAnalysisHandlers({ ipcMain, analysisProcess, commands, fileAccess }) {
  ipcMain.handle(analysis.start, async (_event, payload) => {
    const { request, input } = parseAnalysisRequest(payload, commands);
    if (input) request[input.field] = fileAccess.input(input.kind, request[input.field]);
    if (request.checkpoint) request.checkpoint = resolveCheckpoint(request.checkpoint, fileAccess);
    if (request.command !== "restore_state") return analysisProcess.requestAnalysis(request);

    const options = request.parameters ?? {};
    const checkpointErrors = options.reportCheckpointErrors === true ? {} : null;
    try {
      request.parameters = resolveCheckpoint(options, fileAccess, checkpointErrors);
      if (checkpointErrors) request.parameters.reportCheckpointErrors = true;
      for (const field of ["reportPairedCountColumns", "reportPathwayHighlights"]) {
        if (options[field] === true) request.parameters[field] = true;
      }
    } catch (error) {
      // Discard the previous workspace even if file authorization fails.
      await analysisProcess.requestAnalysis({
        command: "restore_state", parameters: { analysisStateRds: null, gseaStateRds: null },
      });
      throw error;
    }
    const restored = await analysisProcess.requestAnalysis(request);
    if (!checkpointErrors || !Object.keys(checkpointErrors).length) return restored;
    return { ...restored, checkpointErrors: { ...restored.checkpointErrors, ...checkpointErrors } };
  });
  ipcMain.handle(analysis.cancel, async (_event, taskId) => {
    return analysisProcess.cancelAnalysis(validateTaskId(taskId));
  });
}

module.exports = { registerAnalysisHandlers };
