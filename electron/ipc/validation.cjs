function isRecord(value) {
  return value !== null && typeof value === "object" && !Array.isArray(value);
}

function readCheckpointIds(values) {
  const identities = {};
  for (const field of ["analysisStateId", "gseaStateId"]) {
    if (values[field] === undefined) continue;
    const value = values[field];
    if (typeof value !== "string" || !/^[a-zA-Z0-9-]{1,128}$/.test(value)) {
      throw new TypeError("Invalid analysis checkpoint identifier");
    }
    identities[field] = value;
  }
  return identities;
}

function parseAnalysisRequest(payload, commands) {
  if (!isRecord(payload)) throw new TypeError("Analysis request must be an object");
  if (typeof payload.command !== "string" || !Object.hasOwn(commands, payload.command)) {
    throw new TypeError("Analysis request has an unsupported command");
  }
  const request = { command: payload.command };
  if (payload.progressToken !== undefined) {
    if (typeof payload.progressToken !== "string" || !/^[a-zA-Z0-9-]{1,80}$/.test(payload.progressToken)) {
      throw new TypeError("Invalid progress token");
    }
    request.progressToken = payload.progressToken;
  }
  if (payload.checkpoint !== undefined) {
    if (!isRecord(payload.checkpoint)) throw new TypeError("Invalid analysis checkpoint");
    const { analysisStateRds, gseaStateRds } = payload.checkpoint;
    for (const file of [analysisStateRds, gseaStateRds]) {
      if (file !== null && (typeof file !== "string" || !file.trim())) {
        throw new TypeError("Invalid analysis checkpoint path");
      }
    }
    request.checkpoint = { analysisStateRds, gseaStateRds, ...readCheckpointIds(payload.checkpoint) };
  }
  let input;
  const entry = Object.entries(commands[request.command].input ?? {})[0];
  if (entry) {
    const [field, { kind }] = entry;
    const value = payload[field];
    if (value !== undefined) {
      const label = kind === "gmt" ? "GMT" : "Analysis";
      if (typeof value !== "string" || value.length === 0) throw new TypeError(`${label} path must be a non-empty string`);
      request[field] = value;
      input = { field, kind };
    }
    if (payload.expectedInputSha256 !== undefined) {
      if (typeof payload.expectedInputSha256 !== "string" || !/^[0-9a-f]{64}$/.test(payload.expectedInputSha256)) {
        throw new TypeError("Invalid expected input checksum");
      }
      request.expectedInputSha256 = payload.expectedInputSha256;
    }
  }
  if (payload.parameters !== undefined) {
    if (!isRecord(payload.parameters)) throw new TypeError("Analysis parameters must be an object");
    request.parameters = payload.parameters;
  }
  if (request.command === "process_data" && payload.allowMageckFailure !== undefined) {
    if (typeof payload.allowMageckFailure !== "boolean") throw new TypeError("Invalid MAGeCK failure option");
    request.allowMageckFailure = payload.allowMageckFailure;
  }
  return { request, input };
}

function validateTaskId(taskId) {
  if (typeof taskId !== "string" || !/^request-\d+$/.test(taskId)) throw new TypeError("Invalid analysis task id");
  return taskId;
}

module.exports = { parseAnalysisRequest, readCheckpointIds, validateTaskId };
