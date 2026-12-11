/* Runs the WebAssembly build of wave_web.cpp in a background thread.
 *
 * Page -> worker: {type: "run", params: {N, K, R, S, c, pulseX, pulseY, pulseR, saveEvery}}
 * Worker -> page: {type: "progress", step, K}
 *                 {type: "done", result}   (same layout the local app's server produced)
 *                 {type: "error", message}
 * To cancel, the page terminates this worker.
 */
importScripts("wave.js");

const MAX_VIEW_GRID = 120;   // the page draws at most ~120x120 cells per frame

const snapName = s => (s <= 99 ? `phi0${s}.out` : `phi${s}.out`);
const numbers = text => text.split(/\s+/).filter(Boolean).map(Number);

self.onmessage = async (e) => {
  if (e.data.type !== "run") return;
  try {
    self.postMessage({ type: "done", result: await run(e.data.params) });
  } catch (err) {
    self.postMessage({ type: "error", message: String(err && err.message || err) });
  }
};

async function run(p) {
  const n = p.N, K = p.K;
  const stride = Math.max(1, Math.ceil(n / MAX_VIEW_GRID));
  const keep = [];
  for (let i = 0; i < n; i += stride) keep.push(i);
  if (keep[keep.length - 1] !== n - 1) keep.push(n - 1);

  const frames = [], steps = [];
  let FS = null, lastPosted = 0, nextHarvest = 0, log = [];
  const isSaved = s => s % p.saveEvery === 0 || s === K;

  // read one snapshot written by the program, keep a thinned copy, delete the file
  function harvest(step) {
    const path = "/run/" + snapName(step);
    let text;
    try { text = FS.readFile(path, { encoding: "utf8" }); } catch (_) { return; }
    const v = numbers(text);
    if (v.length !== n * n) throw new Error(`${snapName(step)} has ${v.length} values, expected ${n * n}`);
    const sub = new Float32Array(keep.length * keep.length);
    let q = 0;
    for (const j of keep) for (const i of keep) sub[q++] = v[j * n + i];
    frames.push(sub); steps.push(step);
    FS.unlink(path);
  }
  // snapshots are written at the end of a step; the next "time step" line means it is closed
  function harvestUpTo(stepDone) {
    for (; nextHarvest <= stepDone; nextHarvest++) if (isSaved(nextHarvest)) harvest(nextHarvest);
  }

  const t0 = performance.now();
  const Module = await createWaveModule({
    print(line) {
      const m = /time step (\d+)/.exec(line);
      if (m) {
        const k = +m[1];
        if (k > 0) harvestUpTo(k - 1);
        const now = performance.now();
        if (now - lastPosted > 100 || k === K) { lastPosted = now; self.postMessage({ type: "progress", step: k, K }); }
      } else if (line.trim()) {
        log = log.concat(line).slice(-20);
      }
    },
    printErr(line) { log = log.concat(line).slice(-20); },
  });
  FS = Module.FS;
  FS.mkdir("/run"); FS.chdir("/run");

  const args = [p.N, p.K, p.R, p.S, p.c, p.pulseX, p.pulseY, p.pulseR, p.saveEvery].map(String);
  let status = 0;
  try { Module.callMain(args); }
  catch (err) {
    if (err && err.name === "ExitStatus") status = err.status;
    else throw new Error("the program crashed: " + (err && err.message || err) + "\n" + log.join("\n"));
  }
  if (status !== 0) throw new Error(`the program stopped (exit code ${status})\n` + log.join("\n"));
  harvestUpTo(K);
  const seconds = (performance.now() - t0) / 1000;
  if (!frames.length) throw new Error("the program finished but wrote no snapshots");

  // instability check, as in the local app
  let lo = Infinity, hi = -Infinity, start = 0;
  for (const v of frames[0]) start = Math.max(start, Math.abs(v));
  for (const f of frames) for (const v of f) { if (v < lo) lo = v; if (v > hi) hi = v; }
  const peak = Math.max(Math.abs(lo), Math.abs(hi));
  if (!isFinite(peak) || peak > 50 * (start || 1)) {
    throw new Error(`the run became unstable: the wave grew to ${peak.toPrecision(3)} ` +
      `(it started at ${start.toPrecision(3)}).\nStability number c·Δt/h was ${(p.c * p.N / p.K).toFixed(2)}; ` +
      `keep it below about 0.7 by raising the time steps K or lowering the wave speed c.`);
  }

  // pack to one byte per value (256 levels between lo and hi)
  const span = hi - lo || 1, per = keep.length * keep.length;
  const bytes = new Uint8Array(per * frames.length);
  frames.forEach((f, k) => { for (let q = 0; q < per; q++) bytes[k * per + q] = Math.round((f[q] - lo) / span * 255); });

  const read = name => { try { return numbers(FS.readFile("/run/" + name, { encoding: "utf8" })); } catch (_) { return []; } };
  let xmid = read("xmid.out"), ymid = read("ymid.out");
  if (xmid.length !== n) xmid = Array.from({ length: n }, (_, i) => (i + 0.5) / n);
  if (ymid.length !== n) ymid = Array.from({ length: n }, (_, j) => (j + 0.5) / n);

  return {
    nx: keep.length, ny: keep.length,
    x: keep.map(i => xmid[i]), y: keep.map(j => ymid[j]),
    lo, hi, steps, lastStep: K,
    bytes,                                  // Uint8Array, frames one after another
    energy: read("energy.out"),
    obstacleX: read("ax.out"), obstacleY: read("ay.out"),
    params: p, seconds: +seconds.toFixed(2), viewStride: stride,
  };
}
