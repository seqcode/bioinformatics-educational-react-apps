import { useState } from "react";

const MAX_LEN = 30;
const BASE_COLORS = { A: "#2ecc71", C: "#3498db", G: "#f39c12", T: "#e74c3c", "-": "#bbb" };
const DIR_COLOR = { diag: "#27ae60", up: "#2980b9", left: "#d35400" };
const ARROW = { diag: "↖", up: "↑", left: "←" };

const DEFAULT_SEQ1 = "TGAACTCCTACTGTAAG";
const DEFAULT_SEQ2 = "TTGTTCTTACTGTCTAAG";

function sanitize(s) {
  return s.toUpperCase().replace(/[^ACGT]/g, "").slice(0, MAX_LEN);
}

function buildMatrix(seq1, seq2, match, mismatch, gap, mode) {
  const m = seq2.length, n = seq1.length;
  const mat = Array.from({length: m+1}, () =>
    Array.from({length: n+1}, () => ({ score: 0, candidates: [], from: [] }))
  );
  for (let i=0; i<=m; i++) {
    mat[i][0].score = mode === "sw" ? 0 : i * gap;
    if (mode === "nw" && i > 0) mat[i][0].from = ["up"];
  }
  for (let j=0; j<=n; j++) {
    mat[0][j].score = mode === "sw" ? 0 : j * gap;
    if (mode === "nw" && j > 0) mat[0][j].from = ["left"];
  }
  for (let i=1; i<=m; i++) {
    for (let j=1; j<=n; j++) {
      const diag = mat[i-1][j-1].score + (seq1[j-1] === seq2[i-1] ? match : mismatch);
      const up   = mat[i-1][j].score + gap;
      const left = mat[i][j-1].score + gap;
      const candidates = [
        { score: diag, dir: "diag" },
        { score: up,   dir: "up" },
        { score: left, dir: "left" },
      ];
      if (mode === "sw") candidates.push({ score: 0, dir: null });
      const best = Math.max(...candidates.map(c => c.score));
      const froms = candidates.filter(c => c.score === best && c.dir).map(c => c.dir);
      mat[i][j] = { score: best, candidates, from: froms };
    }
  }
  return mat;
}

function traceback(mat, seq1, seq2, mode) {
  const m = seq2.length, n = seq1.length;
  const path = new Set();
  let i, j;
  if (mode === "sw") {
    let best = -Infinity;
    for (let r=1; r<=m; r++) for (let c=1; c<=n; c++) {
      if (mat[r][c].score > best) { best = mat[r][c].score; i = r; j = c; }
    }
  } else { i = m; j = n; }
  const aligned1 = [], aligned2 = [];
  while (true) {
    if (mode === "sw" && mat[i][j].score === 0) break;
    if (mode === "nw" && i === 0 && j === 0) break;
    path.add(`${i},${j}`);
    const dir = mat[i][j].from[0];
    if (!dir) break;
    if (dir === "diag") { aligned1.unshift(seq1[j-1]); aligned2.unshift(seq2[i-1]); i--; j--; }
    else if (dir === "up") { aligned1.unshift("-"); aligned2.unshift(seq2[i-1]); i--; }
    else { aligned1.unshift(seq1[j-1]); aligned2.unshift("-"); j--; }
  }
  if (mode === "nw") path.add("0,0");
  return { path, aligned1, aligned2 };
}

function Cell({ cell, isPath, cellSize }) {
  const [hovered, setHovered] = useState(false);
  const fs = cellSize >= 48 ? 10 : 8;
  return (
    <div
      onMouseEnter={() => setHovered(true)}
      onMouseLeave={() => setHovered(false)}
      style={{
        width: cellSize, height: cellSize,
        background: isPath ? "#fff3cd" : hovered ? "#f0f8ff" : "#fff",
        border: isPath ? "2px solid #f39c12" : "1px solid #e0e0e0",
        borderRadius: 3, boxSizing: "border-box",
        display: "flex", flexDirection: "column",
        alignItems: "center", justifyContent: "center",
        position: "relative", cursor: "default",
        transition: "background 0.15s",
      }}>
      <div style={{ display: "flex", gap: 1, marginBottom: 1 }}>
        {["diag","up","left"].map(dir => {
          const isWinner = (cell.from||[]).includes(dir);
          return (
            <span key={dir} style={{
              fontSize: fs + 1,
              color: isWinner ? DIR_COLOR[dir] : "#ddd",
              fontWeight: isWinner ? "bold" : "normal",
              lineHeight: 1,
            }}>{ARROW[dir]}</span>
          );
        })}
      </div>
      <div style={{
        fontSize: fs + 2, fontWeight: "bold",
        color: isPath ? "#c0392b" : "#222",
      }}>{cell.score}</div>
      {hovered && cell.candidates && cell.candidates.length > 0 && (
        <div style={{
          position: "absolute", bottom: "100%", left: "50%",
          transform: "translateX(-50%)",
          background: "#fff", border: "1px solid #ddd", borderRadius: 4,
          padding: "4px 6px", fontSize: 9, zIndex: 10,
          whiteSpace: "nowrap", boxShadow: "0 2px 8px rgba(0,0,0,0.12)",
          pointerEvents: "none",
        }}>
          {cell.candidates.filter(c => c.dir).map(c => (
            <div key={c.dir} style={{
              color: (cell.from||[]).includes(c.dir) ? DIR_COLOR[c.dir] : "#999",
              fontWeight: (cell.from||[]).includes(c.dir) ? "bold" : "normal",
            }}>
              {ARROW[c.dir]} {c.score}
            </div>
          ))}
          {cell.candidates.find(c => !c.dir) && (
            <div style={{ color: "#aaa" }}>0 (SW floor)</div>
          )}
        </div>
      )}
    </div>
  );
}

function AlignmentDisplay({ aligned1, aligned2 }) {
  if (!aligned1.length) return null;
  const len = aligned1.length;
  const nMatch = aligned1.filter((b,i) => b !== "-" && aligned2[i] !== "-" && b === aligned2[i]).length;
  const nGap = aligned1.filter(b=>b==="-").length + aligned2.filter(b=>b==="-").length;
  const nMismatch = len - nMatch - nGap;
  const mid = aligned1.map((b,i) => (b !== "-" && aligned2[i] !== "-" && b === aligned2[i]) ? "|" : " ").join("");
  return (
    <div style={{ marginTop: 8 }}>
      <div style={{ fontFamily: "monospace", fontSize: 14, lineHeight: 1.7 }}>
        <div style={{ display: "flex" }}>
          <span style={{ color: "#666", minWidth: 52, display: "inline-block" }}>Seq 1:</span>
          <span>{aligned1.map((b,i) => <span key={i} style={{ color: BASE_COLORS[b]||"#bbb", fontWeight:"bold" }}>{b}</span>)}</span>
        </div>
        <div style={{ display: "flex" }}>
          <span style={{ minWidth: 52, display: "inline-block" }}></span>
          <pre style={{ margin: 0, fontFamily: "monospace", fontSize: 14, lineHeight: 1.7, color: "#999" }}>{mid}</pre>
        </div>
        <div style={{ display: "flex" }}>
          <span style={{ color: "#666", minWidth: 52, display: "inline-block" }}>Seq 2:</span>
          <span>{aligned2.map((b,i) => <span key={i} style={{ color: BASE_COLORS[b]||"#bbb", fontWeight:"bold" }}>{b}</span>)}</span>
        </div>
      </div>
      <div style={{ marginTop: 6, fontSize: 11, color: "#888" }}>
        Length: {len} · Matches: {nMatch} · Mismatches: {nMismatch} · Gaps: {nGap} · Identity: {(nMatch/len*100).toFixed(1)}%
      </div>
    </div>
  );
}

function AlgorithmPanel({ mode }) {
  const [open, setOpen] = useState(false);
  const nw = mode === "nw";
  return (
    <div style={{ border: "1px solid #e8e8e8", borderRadius: 6, overflow: "hidden", marginBottom: 16 }}>
      <button onClick={() => setOpen(o => !o)} style={{
        width: "100%", textAlign: "left", padding: "8px 12px",
        background: "#fafafa", border: "none", cursor: "pointer",
        display: "flex", justifyContent: "space-between", alignItems: "center",
        fontSize: 13, color: "#444", fontWeight: 600,
      }}>
        <span>{nw ? "Needleman-Wunsch" : "Smith-Waterman"} — algorithm</span>
        <span style={{ fontSize: 11, color: "#aaa" }}>{open ? "▲ hide" : "▼ show"}</span>
      </button>
      {open && (
        <div style={{ padding: "12px 16px", background: "#fff", fontSize: 12, lineHeight: 1.8 }}>
          {nw ? (
            <>
              <p style={{ margin: "0 0 8px", color: "#555" }}>
                <strong>Global alignment</strong> — aligns the full length of both sequences.
                The matrix is initialised with gap penalties along the first row and column, and every cell is filled using:
              </p>
              <div style={{ fontFamily: "monospace", background: "#f6f8fa", borderRadius: 4, padding: "8px 12px", marginBottom: 8 }}>
                <div>F(i, j) = max &#123;</div>
                <div style={{ paddingLeft: 24 }}>F(i−1, j−1) + s(aᵢ, bⱼ),&nbsp;&nbsp;<span style={{ color: DIR_COLOR.diag }}>↖ match/mismatch</span></div>
                <div style={{ paddingLeft: 24 }}>F(i−1, j) + gap,&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<span style={{ color: DIR_COLOR.up }}>↑ gap in seq 1</span></div>
                <div style={{ paddingLeft: 24 }}>F(i, j−1) + gap&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<span style={{ color: DIR_COLOR.left }}>← gap in seq 2</span></div>
                <div>&#125;</div>
              </div>
              <p style={{ margin: "0 0 4px", color: "#555" }}>
                where <code>s(a,b) = match</code> if <code>a = b</code>, else <code>mismatch</code>.
                Initialisation: <code>F(i,0) = i × gap</code>, <code>F(0,j) = j × gap</code>.
                The optimal score is at <strong>F(m, n)</strong>; traceback starts there and follows arrows to (0, 0).
              </p>
            </>
          ) : (
            <>
              <p style={{ margin: "0 0 8px", color: "#555" }}>
                <strong>Local alignment</strong> — finds the highest-scoring subsequence pair.
                The first row and column are zero, and a zero floor prevents negative scores propagating:
              </p>
              <div style={{ fontFamily: "monospace", background: "#f6f8fa", borderRadius: 4, padding: "8px 12px", marginBottom: 8 }}>
                <div>H(i, j) = max &#123;</div>
                <div style={{ paddingLeft: 24 }}>0,&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<span style={{ color: "#aaa" }}>SW floor</span></div>
                <div style={{ paddingLeft: 24 }}>H(i−1, j−1) + s(aᵢ, bⱼ),&nbsp;&nbsp;<span style={{ color: DIR_COLOR.diag }}>↖ match/mismatch</span></div>
                <div style={{ paddingLeft: 24 }}>H(i−1, j) + gap,&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<span style={{ color: DIR_COLOR.up }}>↑ gap in seq 1</span></div>
                <div style={{ paddingLeft: 24 }}>H(i, j−1) + gap&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<span style={{ color: DIR_COLOR.left }}>← gap in seq 2</span></div>
                <div>&#125;</div>
              </div>
              <p style={{ margin: "0 0 4px", color: "#555" }}>
                Initialisation: <code>H(i,0) = H(0,j) = 0</code>.
                The optimal score is the <strong>maximum value anywhere in the matrix</strong>.
                Traceback starts from that cell and stops when a zero is reached.
              </p>
            </>
          )}
        </div>
      )}
    </div>
  );
}

function Legend() {
  return (
    <div style={{
      background: "#fafafa", border: "1px solid #eee", borderRadius: 8,
      padding: "12px 16px", fontSize: 12, marginBottom: 16,
      display: "flex", gap: 24, flexWrap: "wrap", alignItems: "center",
    }}>
      <div style={{ fontWeight: 600, color: "#444" }}>Legend</div>
      {[["↖","diag","Match/Mismatch"],["↑","up","Gap in Seq 1"],["←","left","Gap in Seq 2"]].map(([arr,dir,lbl]) => (
        <div key={dir} style={{ display: "flex", alignItems: "center", gap: 5 }}>
          <span style={{ color: DIR_COLOR[dir], fontWeight: "bold", fontSize: 16 }}>{arr}</span>
          <span style={{ color: "#666" }}>{lbl}</span>
        </div>
      ))}
      <div style={{ display: "flex", alignItems: "center", gap: 5 }}>
        <div style={{ width: 14, height: 14, background: "#fff3cd", border: "2px solid #f39c12", borderRadius: 2 }} />
        <span style={{ color: "#666" }}>Optimal path</span>
      </div>
      <span style={{ fontSize: 10, color: "#bbb" }}>Hover cells for candidate scores</span>
    </div>
  );
}

export default function App() {
  const [seq1, setSeq1] = useState(DEFAULT_SEQ1);
  const [seq2, setSeq2] = useState(DEFAULT_SEQ2);
  const [seq1Err, setSeq1Err] = useState(null);
  const [seq2Err, setSeq2Err] = useState(null);
  const [mode, setMode] = useState("nw");
  const [match, setMatch] = useState(1);
  const [mismatch, setMismatch] = useState(-1);
  const [gap, setGap] = useState(-2);
  const [result, setResult] = useState(null);
  const [error, setError] = useState(null);

  function handleSeq(val, which) {
    const san = sanitize(val);
    const err = val.length > MAX_LEN ? `Truncated to ${MAX_LEN} bases.` : null;
    if (which === 1) { setSeq1(san); setSeq1Err(err); }
    else { setSeq2(san); setSeq2Err(err); }
  }

  function run() {
    try {
      if (!seq1 || !seq2) { setError("Both sequences must be non-empty."); return; }
      const mat = buildMatrix(seq1, seq2, match, mismatch, gap, mode);
      const { path, aligned1, aligned2 } = traceback(mat, seq1, seq2, mode);
      const score = mode === "sw"
        ? Math.max(...mat.flat().map(c => c.score))
        : mat[seq2.length][seq1.length].score;
      setResult({ mat, path, aligned1, aligned2, score });
      setError(null);
    } catch(e) {
      setError("Alignment failed: " + e.message);
    }
  }

  const cellSize = result
    ? Math.max(36, Math.min(52, Math.floor(540 / (Math.max(seq1.length, seq2.length) + 1))))
    : 44;

  return (
    <div style={{ fontFamily: "system-ui, sans-serif", maxWidth: 960, margin: "0 auto", padding: 24, color: "#222" }}>
      <h2 style={{ margin: "0 0 4px", fontWeight: 700, letterSpacing: -0.5 }}>Pairwise Sequence Alignment</h2>
      <p style={{ color: "#666", margin: "0 0 20px", fontSize: 13 }}>
        Needleman-Wunsch (global) and Smith-Waterman (local) alignment via dynamic programming.
        Hover over any cell to see candidate scores. Highlighted cells show the optimal alignment path.
      </p>

      {/* Controls */}
      <div style={{ display: "flex", gap: 16, flexWrap: "wrap", marginBottom: 16, alignItems: "flex-start" }}>
        {/* Sequences */}
        <div style={{ flex: "1 1 280px", display: "flex", flexDirection: "column", gap: 10 }}>
          {[{label:"Sequence 1",val:seq1,err:seq1Err,n:1},{label:"Sequence 2",val:seq2,err:seq2Err,n:2}].map(({label,val,err,n}) => (
            <div key={n}>
              <label style={{ fontSize: 12, color: "#666", display: "block", marginBottom: 2 }}>{label}</label>
              <input type="text" value={val} onChange={e => handleSeq(e.target.value, n)}
                style={{
                  width: "100%", fontFamily: "monospace", fontSize: 14, padding: "6px 8px",
                  border: `1px solid ${err ? "#e74c3c" : "#ddd"}`, borderRadius: 4, boxSizing: "border-box",
                  letterSpacing: 2,
                }} />
              {err && <div style={{ fontSize: 11, color: "#e74c3c", marginTop: 2 }}>{err}</div>}
              <div style={{ fontSize: 10, color: "#bbb", marginTop: 2 }}>ACGT only · max {MAX_LEN} bases · {val.length} entered</div>
            </div>
          ))}
        </div>

        {/* Parameters */}
        <div style={{ display: "flex", flexDirection: "column", gap: 10, minWidth: 180 }}>
          <div>
            <label style={{ fontSize: 12, color: "#666", display: "block", marginBottom: 2 }}>Algorithm</label>
            <div style={{ display: "flex" }}>
              {[["nw","Needleman-Wunsch"],["sw","Smith-Waterman"]].map(([val,lbl]) => (
                <button key={val} onClick={() => setMode(val)} style={{
                  padding: "5px 10px", fontSize: 12, border: "1px solid #ddd",
                  background: mode === val ? "#222" : "#fff",
                  color: mode === val ? "#fff" : "#444",
                  cursor: "pointer",
                  borderRadius: val === "nw" ? "4px 0 0 4px" : "0 4px 4px 0",
                  marginLeft: val === "sw" ? -1 : 0,
                }}>{lbl}</button>
              ))}
            </div>
          </div>
          {[
            {label:"Match score", val:match, set:setMatch},
            {label:"Mismatch penalty", val:mismatch, set:setMismatch},
            {label:"Gap penalty", val:gap, set:setGap},
          ].map(({label,val,set}) => (
            <div key={label}>
              <label style={{ fontSize: 12, color: "#666", display: "block", marginBottom: 2 }}>{label}</label>
              <input type="number" value={val} onChange={e => set(Number(e.target.value))}
                style={{ width: 70, padding: "4px 6px", border: "1px solid #ddd", borderRadius: 4, fontSize: 13 }} />
            </div>
          ))}
          <button onClick={run} style={{
            padding: "9px 16px", background: "#222", color: "#fff",
            border: "none", borderRadius: 4, cursor: "pointer", fontWeight: 600, fontSize: 13, marginTop: 4,
          }}>Align</button>
          {error && <div style={{ fontSize: 11, color: "#e74c3c" }}>{error}</div>}
        </div>
      </div>

      {/* Algorithm panel + Legend below controls */}
      <AlgorithmPanel mode={mode} />
      <Legend />

      {/* Matrix */}
      {result && (() => {
        const { mat, path, aligned1, aligned2, score } = result;
        const m = seq2.length, n = seq1.length;
        const colStride = cellSize + 2;
        return (
          <div>
            <div style={{ marginBottom: 8, fontSize: 13 }}>
              <strong>{mode === "nw" ? "Needleman-Wunsch" : "Smith-Waterman"}</strong>
              {" "}optimal score:{" "}
              <span style={{ color: "#c0392b", fontWeight: "bold", fontSize: 16 }}>{score}</span>
            </div>

            <div style={{ overflowX: "auto" }}>
              <div style={{ display: "inline-block" }}>
                {/* Seq1 header */}
                <div style={{ display: "flex", paddingLeft: cellSize * 1.5 + 2 }}>
                  <div style={{ width: colStride, flexShrink: 0 }} />
                  {seq1.split("").map((b, j) => (
                    <div key={j} style={{
                      width: colStride, flexShrink: 0,
                      textAlign: "center", fontFamily: "monospace",
                      fontWeight: "bold", color: BASE_COLORS[b], fontSize: 13, marginBottom: 2,
                    }}>{b}</div>
                  ))}
                </div>

                {/* Rows */}
                {Array.from({length: m+1}, (_, i) => (
                  <div key={i} style={{ display: "flex", alignItems: "center", marginBottom: 2 }}>
                    <div style={{
                      width: cellSize, flexShrink: 0, textAlign: "center",
                      fontFamily: "monospace", fontWeight: "bold",
                      color: i > 0 ? BASE_COLORS[seq2[i-1]] : "transparent", fontSize: 13,
                    }}>{i > 0 ? seq2[i-1] : ""}</div>
                    <div style={{
                      width: cellSize * 0.5 + 2, flexShrink: 0,
                      textAlign: "right", paddingRight: 4, fontSize: 10, color: "#bbb",
                    }}>{i}</div>
                    {Array.from({length: n+1}, (_, j) => (
                      <div key={j} style={{ marginRight: j < n ? 2 : 0, flexShrink: 0 }}>
                        <Cell cell={mat[i][j]} isPath={path.has(`${i},${j}`)} cellSize={cellSize} />
                      </div>
                    ))}
                  </div>
                ))}

                {/* Col index row */}
                <div style={{ display: "flex", paddingLeft: cellSize * 1.5 + 2 }}>
                  {Array.from({length: n+1}, (_, j) => (
                    <div key={j} style={{
                      width: colStride, flexShrink: 0,
                      textAlign: "center", fontSize: 10, color: "#bbb",
                    }}>{j}</div>
                  ))}
                </div>
              </div>
            </div>

            {/* Alignment result */}
            <div style={{
              marginTop: 20, padding: "12px 16px",
              background: "#fafafa", border: "1px solid #eee", borderRadius: 8,
            }}>
              <div style={{ fontSize: 13, fontWeight: 600, marginBottom: 6, color: "#444" }}>Optimal Alignment</div>
              <AlignmentDisplay aligned1={aligned1} aligned2={aligned2} />
            </div>
          </div>
        );
      })()}
    </div>
  );
}
