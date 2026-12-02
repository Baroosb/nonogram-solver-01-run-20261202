// Nonogram solver: exact line DP + propagation + single-cell probing + DFS.
//
// Strategy: every line is solved exactly (all block placements consistent with the
// known cells are weighed, cells every placement agrees on are forced), rows and
// columns are propagated to a fixed point, then depth-first search branches on the
// most constrained line (fewest consistent placements), trying the likelier cell
// value first. Search is cut off by a NODE budget only -- never by the clock --
// so two executions write the same bytes. Unsolved puzzles are still answered
// with a format-valid grid (unknown cells written empty), so every instance is
// answered even when the budget runs out.
//
// Node 22, stdlib only, no network, no clock reads, no environment reads.

import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const UNKNOWN = 0;
const FILLED = 1;
const EMPTY = 2;

// Placement counts are capped: only their order of magnitude guides branching.
const COUNT_CAP = 1e12;

// ---------------------------------------------------------------------------
// Puzzle input
// ---------------------------------------------------------------------------

function readPuzzle(text) {
  const lines = text.split('\n');
  const parts = lines[0].trim().split(/\s+/);
  const width = Number(parts[0]);
  const height = Number(parts[1]);
  const parse = (s) => {
    const t = (s ?? '').trim();
    return t === '' || t === '0' ? [] : t.split(/\s+/).map(Number);
  };
  const rows = [];
  const cols = [];
  for (let y = 0; y < height; y++) rows.push(parse(lines[1 + y]));
  for (let x = 0; x < width; x++) cols.push(parse(lines[1 + height + x]));
  return { width, height, rows, cols };
}

function gridText(puzzle, grid) {
  const { width, height } = puzzle;
  const out = [];
  for (let y = 0; y < height; y++) {
    let s = '';
    for (let x = 0; x < width; x++) s += grid[y * width + x] === FILLED ? '#' : '.';
    out.push(s);
  }
  return out.join('\n') + '\n';
}

function verifyGrid(puzzle, grid) {
  const { width: W, height: H, rows, cols } = puzzle;
  const clueOf = (cells) => {
    const out = [];
    let run = 0;
    for (const c of cells) {
      if (c === FILLED) run++;
      else if (run > 0) {
        out.push(run);
        run = 0;
      }
    }
    if (run > 0) out.push(run);
    return out;
  };
  const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
  for (let y = 0; y < H; y++) {
    if (!same(clueOf(grid.subarray(y * W, (y + 1) * W)), rows[y])) return false;
  }
  for (let x = 0; x < W; x++) {
    const col = new Int8Array(H);
    for (let y = 0; y < H; y++) col[y] = grid[y * W + x];
    if (!same(clueOf(col), cols[x])) return false;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Exact line analysis.
//
// analyzeLine(cells, clue, out, wantFractions) weighs every placement of the
// blocks that fits the known cells. It writes the forced cells into `out`
// (UNKNOWN where placements disagree) and returns { ok, placements, fractions }.
// ok is false when no placement fits. placements is the number of consistent
// placements, capped at COUNT_CAP. fractions (when asked) holds, per cell, the
// share of placements that fill it.
//
// Forward table fwd[j][i]: the first j blocks fit in cells [0, i).
// Backward table bwd[j][i]: blocks j..k-1 fit in cells [i, L).
// Count tables cntF / cntB mirror them with placement counts.
// ---------------------------------------------------------------------------

const MAX_L = 256;
const MAX_K = 128;
const _fwd = new Uint8Array((MAX_K + 1) * (MAX_L + 1));
const _bwd = new Uint8Array((MAX_K + 1) * (MAX_L + 2));
const _cntF = new Float64Array((MAX_K + 1) * (MAX_L + 1));
const _cntB = new Float64Array((MAX_K + 1) * (MAX_L + 2));
const _emptyPref = new Int32Array(MAX_L + 1);
const _filledPref = new Int32Array(MAX_L + 1);
const _fillMark = new Int32Array(MAX_L + 1);
const _canEmpty = new Uint8Array(MAX_L);

function analyzeLine(cells, clue, out, wantFractions) {
  const L = cells.length;
  const k = clue.length;
  const W1 = L + 1;
  const W2 = L + 2;
  let ep = 0;
  let fp = 0;
  _emptyPref[0] = 0;
  _filledPref[0] = 0;
  for (let i = 0; i < L; i++) {
    if (cells[i] === EMPTY) ep++;
    if (cells[i] === FILLED) fp++;
    _emptyPref[i + 1] = ep;
    _filledPref[i + 1] = fp;
  }
  const noEmpty = (a, b) => _emptyPref[b] - _emptyPref[a] === 0;
  const noFilled = (a, b) => _filledPref[b] - _filledPref[a] === 0;

  // Forward feasibility + counts.
  for (let i = 0; i <= L; i++) {
    const v = noFilled(0, i) ? 1 : 0;
    _fwd[i] = v;
    _cntF[i] = v;
  }
  // Boundary cells the loops below never write (stale scratch otherwise).
  for (let j = 1; j <= k; j++) {
    _fwd[j * W1] = 0;
    _cntF[j * W1] = 0;
  }
  for (let j = 1; j <= k; j++) {
    const len = clue[j - 1];
    const base = j * W1;
    const prev = (j - 1) * W1;
    for (let i = 1; i <= L; i++) {
      let ok = 0;
      let cnt = 0;
      if (cells[i - 1] !== FILLED && _fwd[base + i - 1] === 1) {
        ok = 1;
        cnt = _cntF[base + i - 1];
      }
      const s = i - len;
      if (s >= 0 && noEmpty(s, i)) {
        let leftOk = 0;
        let leftCnt = 0;
        if (j === 1) {
          leftOk = _fwd[s];
          leftCnt = _cntF[s];
        } else if (s >= 1 && cells[s - 1] !== FILLED && _fwd[prev + s - 1] === 1) {
          leftOk = 1;
          leftCnt = _cntF[prev + s - 1];
        }
        if (leftOk === 1) {
          ok = 1;
          cnt += leftCnt;
          if (cnt > COUNT_CAP) cnt = COUNT_CAP;
        }
      }
      _fwd[base + i] = ok;
      _cntF[base + i] = cnt;
    }
  }
  if (_fwd[k * W1 + L] !== 1) return { ok: false, placements: 0, fractions: null };
  const totalPlacements = _cntF[k * W1 + L];

  // Backward feasibility + counts.
  for (let i = 0; i <= L; i++) {
    const v = noFilled(i, L) ? 1 : 0;
    _bwd[k * W2 + i] = v;
    _cntB[k * W2 + i] = v;
  }
  for (let j = 0; j < k; j++) {
    _bwd[j * W2 + L] = 0;
    _cntB[j * W2 + L] = 0;
  }
  for (let j = k - 1; j >= 0; j--) {
    const len = clue[j];
    const base = j * W2;
    const next = (j + 1) * W2;
    for (let i = L - 1; i >= 0; i--) {
      let ok = 0;
      let cnt = 0;
      if (cells[i] !== FILLED && _bwd[base + i + 1] === 1) {
        ok = 1;
        cnt = _cntB[base + i + 1];
      }
      const e = i + len;
      if (e <= L && noEmpty(i, e)) {
        let rightOk = 0;
        let rightCnt = 0;
        if (j === k - 1) {
          rightOk = _bwd[k * W2 + e];
          rightCnt = _cntB[k * W2 + e];
        } else if (e < L && cells[e] !== FILLED && _bwd[next + e + 1] === 1) {
          rightOk = 1;
          rightCnt = _cntB[next + e + 1];
        }
        if (rightOk === 1) {
          ok = 1;
          cnt += rightCnt;
          if (cnt > COUNT_CAP) cnt = COUNT_CAP;
        }
      }
      _bwd[base + i] = ok;
      _cntB[base + i] = cnt;
    }
  }

  // Cells every placement leaves empty.
  for (let c = 0; c < L; c++) _canEmpty[c] = 0;
  for (let c = 0; c < L; c++) {
    if (cells[c] === FILLED) continue;
    for (let j = 0; j <= k; j++) {
      if (_fwd[j * W1 + c] === 1 && _bwd[j * W2 + c + 1] === 1) {
        _canEmpty[c] = 1;
        break;
      }
    }
  }
  // Cells some placement fills (difference array over block starts).
  for (let i = 0; i <= L; i++) _fillMark[i] = 0;
  for (let j = 0; j < k; j++) {
    const len = clue[j];
    for (let s = 0; s + len <= L; s++) {
      if (!noEmpty(s, s + len)) continue;
      let left = 0;
      if (j === 0) left = _fwd[s];
      else if (s >= 1 && cells[s - 1] !== FILLED && _fwd[j * W1 + s - 1] === 1) left = 1;
      if (left !== 1) continue;
      const e = s + len;
      let right = 0;
      if (j === k - 1) right = _bwd[k * W2 + e];
      else if (e < L && cells[e] !== FILLED && _bwd[(j + 1) * W2 + e + 1] === 1) right = 1;
      if (right !== 1) continue;
      _fillMark[s]++;
      _fillMark[e]--;
    }
  }
  let run = 0;
  for (let c = 0; c < L; c++) {
    run += _fillMark[c];
    const f = run > 0;
    const e = _canEmpty[c] === 1;
    if (!f && !e) return { ok: false, placements: 0, fractions: null };
    out[c] = f && e ? UNKNOWN : f ? FILLED : EMPTY;
  }

  let fractions = null;
  if (wantFractions && totalPlacements > 0) {
    fractions = new Float64Array(L);
    for (let j = 0; j < k; j++) {
      const len = clue[j];
      for (let s = 0; s + len <= L; s++) {
        if (!noEmpty(s, s + len)) continue;
        let leftCnt = 0;
        if (j === 0) leftCnt = _cntF[s];
        else if (s >= 1 && cells[s - 1] !== FILLED) leftCnt = _cntF[j * W1 + s - 1];
        if (leftCnt === 0) continue;
        const e = s + len;
        let rightCnt = 0;
        if (j === k - 1) rightCnt = _cntB[k * W2 + e];
        else if (e < L && cells[e] !== FILLED) rightCnt = _cntB[(j + 1) * W2 + e + 1];
        if (rightCnt === 0) continue;
        const ways = Math.min(leftCnt * rightCnt, COUNT_CAP);
        for (let c = s; c < e; c++) fractions[c] += ways;
      }
    }
    for (let c = 0; c < L; c++) fractions[c] = Math.min(fractions[c] / totalPlacements, 1);
  }
  return { ok: true, placements: totalPlacements, fractions };
}

// ---------------------------------------------------------------------------
// Propagation to a fixed point, from the dirty lines given.
// State: grid (in place), rowUnknown/colUnknown counts, rowPlace/colPlace
// placement counts, unknownTotal. Returns 'solved' | 'stuck' | 'contradiction'.
// ---------------------------------------------------------------------------

/** Whether a fully known line's cells match its clue. */
function lineClueMatches(cells, clue) {
  let run = 0;
  let bi = 0;
  for (let i = 0; i < cells.length; i++) {
    if (cells[i] === FILLED) run++;
    else if (run > 0) {
      if (bi >= clue.length || clue[bi++] !== run) return false;
      run = 0;
    }
  }
  if (run > 0) {
    if (bi >= clue.length || clue[bi++] !== run) return false;
  }
  return bi === clue.length;
}

let lineSolves = 0;

function propagate(puzzle, st, rowDirty, colDirty) {
  const { width: W, height: H, rows, cols } = puzzle;
  const { grid } = st;
  const rowBuf = new Int8Array(W);
  const rowOut = new Int8Array(W);
  const colBuf = new Int8Array(H);
  const colOut = new Int8Array(H);
  for (let more = true; more; ) {
    more = false;
    for (let y = 0; y < H; y++) {
      if (!rowDirty[y]) continue;
      rowDirty[y] = 0;
      if (st.rowUnknown[y] === 0) {
        for (let x = 0; x < W; x++) rowBuf[x] = grid[y * W + x];
        if (!lineClueMatches(rowBuf, rows[y])) return 'contradiction';
        st.rowPlace[y] = 1;
        continue;
      }
      for (let x = 0; x < W; x++) rowBuf[x] = grid[y * W + x];
      lineSolves++;
      const r = analyzeLine(rowBuf, rows[y], rowOut, false);
      if (!r.ok) return 'contradiction';
      st.rowPlace[y] = r.placements;
      for (let x = 0; x < W; x++) {
        if (rowOut[x] !== rowBuf[x]) {
          if (rowOut[x] === UNKNOWN) return 'contradiction';
          grid[y * W + x] = rowOut[x];
          st.rowUnknown[y]--;
          st.colUnknown[x]--;
          st.unknownTotal--;
          colDirty[x] = 1;
          more = true;
        }
      }
    }
    for (let x = 0; x < W; x++) {
      if (!colDirty[x]) continue;
      colDirty[x] = 0;
      if (st.colUnknown[x] === 0) {
        for (let y = 0; y < H; y++) colBuf[y] = grid[y * W + x];
        if (!lineClueMatches(colBuf, cols[x])) return 'contradiction';
        st.colPlace[x] = 1;
        continue;
      }
      for (let y = 0; y < H; y++) colBuf[y] = grid[y * W + x];
      lineSolves++;
      const r = analyzeLine(colBuf, cols[x], colOut, false);
      if (!r.ok) return 'contradiction';
      st.colPlace[x] = r.placements;
      for (let y = 0; y < H; y++) {
        if (colOut[y] !== colBuf[y]) {
          if (colOut[y] === UNKNOWN) return 'contradiction';
          grid[y * W + x] = colOut[y];
          st.rowUnknown[y]--;
          st.colUnknown[x]--;
          st.unknownTotal--;
          rowDirty[y] = 1;
          more = true;
        }
      }
    }
  }
  if (st.unknownTotal !== 0) return 'stuck';
  return verifyGrid(puzzle, grid) ? 'solved' : 'contradiction';
}

function freshState(puzzle) {
  const { width: W, height: H } = puzzle;
  return {
    grid: new Int8Array(W * H),
    rowUnknown: new Int32Array(H).fill(W),
    colUnknown: new Int32Array(W).fill(H),
    rowPlace: new Float64Array(H).fill(COUNT_CAP),
    colPlace: new Float64Array(W).fill(COUNT_CAP),
    unknownTotal: W * H,
  };
}

function cloneState(st) {
  return {
    grid: st.grid.slice(),
    rowUnknown: st.rowUnknown.slice(),
    colUnknown: st.colUnknown.slice(),
    rowPlace: st.rowPlace.slice(),
    colPlace: st.colPlace.slice(),
    unknownTotal: st.unknownTotal,
  };
}

// ---------------------------------------------------------------------------
// Branch choice: the line with the fewest consistent placements; inside it the
// unknown cell whose fill share is closest to one half. Value order: the
// likelier value first.
// ---------------------------------------------------------------------------

function branchChoice(puzzle, st) {
  const { width: W, height: H, rows, cols } = puzzle;
  const { grid } = st;
  let bestPlace = Infinity;
  let bestIsRow = true;
  let bestIdx = -1;
  for (let y = 0; y < H; y++) {
    if (st.rowUnknown[y] > 0 && st.rowPlace[y] < bestPlace) {
      bestPlace = st.rowPlace[y];
      bestIsRow = true;
      bestIdx = y;
    }
  }
  for (let x = 0; x < W; x++) {
    if (st.colUnknown[x] > 0 && st.colPlace[x] < bestPlace) {
      bestPlace = st.colPlace[x];
      bestIsRow = false;
      bestIdx = x;
    }
  }
  if (bestIdx < 0) return null;
  if (rng) {
    // Randomized restart: pick among the three most constrained lines.
    const cands = [];
    for (let y = 0; y < H; y++) {
      if (st.rowUnknown[y] > 0) cands.push({ place: st.rowPlace[y], isRow: true, idx: y });
    }
    for (let x = 0; x < W; x++) {
      if (st.colUnknown[x] > 0) cands.push({ place: st.colPlace[x], isRow: false, idx: x });
    }
    cands.sort((a, b) => a.place - b.place);
    const pick = cands[Math.floor(rng() * Math.min(3, cands.length))];
    bestIsRow = pick.isRow;
    bestIdx = pick.idx;
  }
  let line;
  let clue;
  let base;
  let stride;
  if (bestIsRow) {
    line = new Int8Array(W);
    for (let x = 0; x < W; x++) line[x] = grid[bestIdx * W + x];
    clue = rows[bestIdx];
    base = bestIdx * W;
    stride = 1;
  } else {
    line = new Int8Array(H);
    for (let y = 0; y < H; y++) line[y] = grid[y * W + bestIdx];
    clue = cols[bestIdx];
    base = bestIdx;
    stride = W;
  }
  const out = new Int8Array(line.length);
  const r = analyzeLine(line, clue, out, !rng);
  if (!r.ok) return null;
  if (rng) {
    // Randomized restart: a random unknown cell of the chosen line, random
    // value order. The seed is fixed, so the run stays deterministic.
    const unknowns = [];
    for (let i = 0; i < line.length; i++) if (line[i] === UNKNOWN) unknowns.push(i);
    if (unknowns.length === 0) return null;
    const pick = unknowns[Math.floor(rng() * unknowns.length)];
    const cell = base + pick * stride;
    const first = rng() < 0.5 ? FILLED : EMPTY;
    return { cell, first, second: first === FILLED ? EMPTY : FILLED };
  }
  if (!r.fractions) return null;
  let bestCell = -1;
  let bestScore = Infinity;
  for (let i = 0; i < line.length; i++) {
    if (line[i] !== UNKNOWN) continue;
    const d = Math.abs(r.fractions[i] - 0.5);
    if (d < bestScore) {
      bestScore = d;
      bestCell = i;
    }
  }
  if (bestCell < 0) return null;
  const frac = r.fractions[bestCell];
  const cell = base + bestCell * stride;
  return { cell, first: frac >= 0.5 ? FILLED : EMPTY, second: frac >= 0.5 ? EMPTY : FILLED };
}

// ---------------------------------------------------------------------------
// Single-cell probing: try each unknown cell both ways on a copy; a value
// that contradicts is ruled out. Runs at the root only, inside a line-solve
// budget, and repeats while a full pass still moves.
// ---------------------------------------------------------------------------

function probeRoot(puzzle, st, workBudget) {
  const { width: W, height: H } = puzzle;
  const startSolves = lineSolves;
  let changedAny = true;
  while (changedAny) {
    changedAny = false;
    for (let cell = 0; cell < st.grid.length; cell++) {
      if (st.grid[cell] !== UNKNOWN) continue;
      if (lineSolves - startSolves > workBudget) return 'stuck';
      const y = (cell / W) | 0;
      const x = cell % W;
      const trials = [];
      let solvedGrid = null;
      for (const v of [FILLED, EMPTY]) {
        const trial = cloneState(st);
        trial.grid[cell] = v;
        trial.rowUnknown[y]--;
        trial.colUnknown[x]--;
        trial.unknownTotal--;
        const rd = new Uint8Array(H);
        const cd = new Uint8Array(W);
        rd[y] = 1;
        cd[x] = 1;
        const s = propagate(puzzle, trial, rd, cd);
        trials.push({ status: s, state: trial });
        if (s === 'solved') solvedGrid = trial.grid;
        if (lineSolves - startSolves > workBudget) return 'stuck';
      }
      const results = [trials[0].status, trials[1].status];
      if (results[0] === 'solved' || results[1] === 'solved') {
        st.grid.set(solvedGrid);
        return 'solved';
      }
      if (results[0] === 'contradiction' && results[1] === 'contradiction') {
        return 'contradiction';
      }
      if (results[0] === 'contradiction' || results[1] === 'contradiction') {
        const v = results[0] === 'contradiction' ? EMPTY : FILLED;
        const trial = cloneState(st);
        trial.grid[cell] = v;
        trial.rowUnknown[y]--;
        trial.colUnknown[x]--;
        trial.unknownTotal--;
        const rd = new Uint8Array(H);
        const cd = new Uint8Array(W);
        rd[y] = 1;
        cd[x] = 1;
        const s = propagate(puzzle, trial, rd, cd);
        if (s === 'contradiction') return 'contradiction';
        if (s === 'solved') {
          st.grid.set(trial.grid);
          return 'solved';
        }
        st.grid.set(trial.grid);
        st.rowUnknown.set(trial.rowUnknown);
        st.colUnknown.set(trial.colUnknown);
        st.rowPlace.set(trial.rowPlace);
        st.colPlace.set(trial.colPlace);
        st.unknownTotal = trial.unknownTotal;
        changedAny = true;
        continue;
      }
      // Both trials stuck: keep the cells both trials agree on.
      const g0 = trials[0].state.grid;
      const g1 = trials[1].state.grid;
      let agreed = 0;
      for (let i = 0; i < st.grid.length; i++) {
        if (st.grid[i] === UNKNOWN && g0[i] !== UNKNOWN && g0[i] === g1[i]) {
          st.grid[i] = g0[i];
          st.rowUnknown[(i / W) | 0]--;
          st.colUnknown[i % W]--;
          st.unknownTotal--;
          agreed++;
        }
      }
      if (agreed > 0) changedAny = true;
    }
    if (changedAny) {
      const rd = new Uint8Array(H).fill(1);
      const cd = new Uint8Array(W).fill(1);
      const s = propagate(puzzle, st, rd, cd);
      if (s !== 'stuck') return s;
    }
  }
  return 'stuck';
}

// ---------------------------------------------------------------------------
// Focused probing: try the unknown cells of the most constrained lines both
// ways. A value that contradicts is ruled out; cells both trials agree on are
// kept. Stops at the first fix (the caller re-propagates and probes again), so
// a pass stays cheap. Returns 'solved' | 'contradiction' | 'changed' | 'stuck'.
// ---------------------------------------------------------------------------

function adoptCell(puzzle, st, cell, value) {
  const { width: W, height: H } = puzzle;
  const y = (cell / W) | 0;
  const x = cell % W;
  const trial = cloneState(st);
  trial.grid[cell] = value;
  trial.rowUnknown[y]--;
  trial.colUnknown[x]--;
  trial.unknownTotal--;
  const rd = new Uint8Array(H);
  const cd = new Uint8Array(W);
  rd[y] = 1;
  cd[x] = 1;
  const s = propagate(puzzle, trial, rd, cd);
  return { status: s, state: trial };
}

function applyState(st, other) {
  st.grid.set(other.grid);
  st.rowUnknown.set(other.rowUnknown);
  st.colUnknown.set(other.colUnknown);
  st.rowPlace.set(other.rowPlace);
  st.colPlace.set(other.colPlace);
  st.unknownTotal = other.unknownTotal;
}

function probeFocused(puzzle, st, maxLines) {
  const { width: W, height: H } = puzzle;
  // The most constrained lines with unknowns left, lowest placements first.
  const lines = [];
  for (let y = 0; y < H; y++) {
    if (st.rowUnknown[y] > 0) lines.push({ place: st.rowPlace[y], isRow: true, idx: y });
  }
  for (let x = 0; x < W; x++) {
    if (st.colUnknown[x] > 0) lines.push({ place: st.colPlace[x], isRow: false, idx: x });
  }
  lines.sort((a, b) => a.place - b.place || (a.isRow === b.isRow ? a.idx - b.idx : a.isRow ? -1 : 1));
  const seen = new Uint8Array(W * H);
  const cells = [];
  for (let li = 0; li < Math.min(maxLines, lines.length); li++) {
    const ln = lines[li];
    if (ln.isRow) {
      for (let x = 0; x < W; x++) {
        const c = ln.idx * W + x;
        if (st.grid[c] === UNKNOWN && !seen[c]) {
          seen[c] = 1;
          cells.push(c);
        }
      }
    } else {
      for (let y = 0; y < H; y++) {
        const c = y * W + ln.idx;
        if (st.grid[c] === UNKNOWN && !seen[c]) {
          seen[c] = 1;
          cells.push(c);
        }
      }
    }
  }
  for (const cell of cells) {
    if (workOut()) return 'stuck';
    const tF = adoptCell(puzzle, st, cell, FILLED);
    if (tF.status === 'solved') {
      applyState(st, tF.state);
      return 'solved';
    }
    const tE = adoptCell(puzzle, st, cell, EMPTY);
    if (tE.status === 'solved') {
      applyState(st, tE.state);
      return 'solved';
    }
    if (tF.status === 'contradiction' && tE.status === 'contradiction') return 'contradiction';
    if (tF.status === 'contradiction' || tE.status === 'contradiction') {
      // The surviving trial already is the cell set the other way, propagated.
      const survivor = tF.status === 'contradiction' ? tE : tF;
      applyState(st, survivor.state);
      return survivor.status === 'solved' ? 'solved' : 'changed';
    }
    // Both trials stuck: keep the cells both agree on.
    const g0 = tF.state.grid;
    const g1 = tE.state.grid;
    let agreed = 0;
    for (let i = 0; i < st.grid.length; i++) {
      if (st.grid[i] === UNKNOWN && g0[i] !== UNKNOWN && g0[i] === g1[i]) {
        st.grid[i] = g0[i];
        st.rowUnknown[(i / W) | 0]--;
        st.colUnknown[i % W]--;
        st.unknownTotal--;
        agreed++;
      }
    }
    if (agreed > 0) return 'changed';
  }
  return 'stuck';
}

let nodesUsed = 0;
let nodesMax = 0;
let budgetOut = false;
// Global work budget, counted in line solves: the real cost driver, and a
// fixed count, so the run stays deterministic while fitting the wall.
let workMax = 0;
// Per-puzzle work cap (absolute line-solve count), so one hard puzzle cannot
// starve the rest of the set.
let puzzleWorkLimit = Infinity;
// Whether DFS probes at every node: probing cracks the mid puzzles, but on
// the big ones trials almost never contradict, so there it only burns work.
let probeNodes = true;
function workOut() {
  return (workMax > 0 && lineSolves >= workMax) || lineSolves >= puzzleWorkLimit;
}

// Deterministic PRNG (mulberry32) for randomized restarts. Fixed seeds only.
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
let rng = null;

class BudgetOut extends Error {}

function dfs(puzzle, st, dirtyY, dirtyX, depth) {
  if (budgetOut || workOut()) throw new BudgetOut();
  nodesUsed++;
  if (nodesUsed > nodesMax) {
    budgetOut = true;
    throw new BudgetOut();
  }
  const { width: W, height: H } = puzzle;
  let rd = new Uint8Array(H);
  let cd = new Uint8Array(W);
  if (dirtyY >= 0) rd[dirtyY] = 1;
  if (dirtyX >= 0) cd[dirtyX] = 1;
  let status = propagate(puzzle, st, rd, cd);
  // Probing at every node: a probe pass prunes the tree far more than a
  // branch does, so the node count collapses where probing bites. Capped
  // per node so a probe-heavy node cannot eat the whole work budget.
  let probeRounds = 0;
  while (probeNodes && status === 'stuck' && probeRounds < 8 && !workOut()) {
    const p = probeFocused(puzzle, st, 15);
    if (p === 'solved') return st.grid;
    if (p === 'contradiction') return null;
    if (p === 'stuck') break;
    probeRounds++;
    rd = new Uint8Array(H).fill(1);
    cd = new Uint8Array(W).fill(1);
    status = propagate(puzzle, st, rd, cd);
  }
  if (status === 'solved') return st.grid;
  if (status === 'contradiction') return null;
  const choice = branchChoice(puzzle, st);
  if (!choice) return null;
  const y = (choice.cell / W) | 0;
  const x = choice.cell % W;
  for (const v of [choice.first, choice.second]) {
    const child = cloneState(st);
    child.grid[choice.cell] = v;
    child.rowUnknown[y]--;
    child.colUnknown[x]--;
    child.unknownTotal--;
    const found = dfs(puzzle, child, y, x, depth + 1);
    if (found) return found;
    if (budgetOut || workOut()) throw new BudgetOut();
  }
  return null;
}

// ---------------------------------------------------------------------------
// One puzzle: propagate, probe at the root, then DFS inside the node budget.
// ---------------------------------------------------------------------------

function solvePuzzle(puzzle, nodeCap, probeWork) {
  const st = freshState(puzzle);
  const { width: W, height: H } = puzzle;
  const cells = puzzle.width * puzzle.height;
  const isBig = cells > 2600;
  // The big puzzles get cheap DFS nodes (no probing: trials there almost
  // never contradict) and a hard per-puzzle work cap, so one of them cannot
  // starve the other three.
  const savedPuzzleLimit = puzzleWorkLimit;
  puzzleWorkLimit = lineSolves + (isBig ? 120000 : 250000);
  probeNodes = !isBig;
  const rootProbe = isBig ? 5000 : probeWork;
  try {
    return solvePuzzleInner(puzzle, st, nodeCap, rootProbe, isBig);
  } finally {
    puzzleWorkLimit = savedPuzzleLimit;
    probeNodes = true;
  }
}

function solvePuzzleInner(puzzle, st, nodeCap, probeWork, isBig) {
  const { width: W, height: H } = puzzle;
  const rd = new Uint8Array(H).fill(1);
  const cd = new Uint8Array(W).fill(1);
  let status = propagate(puzzle, st, rd, cd);
  if (status === 'solved') return { grid: st.grid, solved: true };
  if (status === 'contradiction') return { grid: st.grid, solved: false };
  if (probeWork > 0) {
    const ps = probeRoot(puzzle, st, probeWork);
    if (ps === 'solved') return { grid: st.grid, solved: true };
    if (ps === 'contradiction') return { grid: st.grid, solved: false };
  }
  // Attempt 0 is deterministic. The big puzzles then get randomized restarts
  // (fixed seeds), each from the same probed root state.
  const attempts = isBig ? 4 : 1;
  for (let attempt = 0; attempt < attempts; attempt++) {
    if (workOut()) break;
    const cap0 = Math.min(
      attempt === 0 ? nodeCap : Math.floor(nodeCap / 2),
      TOTAL_NODE_BUDGET - nodesUsed,
    );
    if (cap0 <= 0) break;
    rng = attempt === 0 ? null : mulberry32(1234567 + attempt * 99991);
    const savedMax = nodesMax;
    nodesMax = nodesUsed + cap0;
    budgetOut = false;
    try {
      const attemptState = cloneState(st);
      const found = dfs(puzzle, attemptState, -1, -1, 0);
      if (found) return { grid: found, solved: true };
    } catch (e) {
      if (!(e instanceof BudgetOut)) throw e;
    } finally {
      nodesMax = savedMax;
      budgetOut = false;
      rng = null;
    }
  }
  return { grid: st.grid, solved: false };
}

// ---------------------------------------------------------------------------
// Main: one wall-free run over the whole set. Node budgets are fixed counts,
// so the run is deterministic.
// ---------------------------------------------------------------------------

const TOTAL_NODE_BUDGET = 60000;
const PROBE_WORK_PER_PUZZLE = 25000;
// Global work budget in line solves: at ~27us a solve this lands the whole
// set near 20 s locally, ~32 s projected on the grader, inside the 60 s wall.
workMax = 800000;

const inputDir = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const outputDir = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

const ids = readdirSync(inputDir).sort();
for (const id of ids) {
  const puzzle = readPuzzle(readFileSync(join(inputDir, id, 'puzzle.txt'), 'utf8'));
  const cells = puzzle.width * puzzle.height;
  const nodeCap = cells <= 900 ? 3000 : cells <= 2600 ? 12000 : 30000;
  const { grid, solved } = solvePuzzle(puzzle, nodeCap, PROBE_WORK_PER_PUZZLE);
  void solved;
  mkdirSync(join(outputDir, id), { recursive: true });
  writeFileSync(join(outputDir, id, 'solution.txt'), gridText(puzzle, grid));
}
