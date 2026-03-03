import { useState, useRef, useEffect, useCallback } from "react";

const BASES = ["A", "C", "G", "T"];
const BASE_COLORS = { A: "#2ecc71", C: "#3498db", G: "#f39c12", T: "#e74c3c" };

const MAX_SEQS = 50;
const MAX_SEQ_LEN = 500;

function sanitizeSeqs(text) {
  return text
    .split("\n")
    .slice(0, MAX_SEQS)
    .map(s => s.trim().toUpperCase().replace(/[^ACGT]/g, "").slice(0, MAX_SEQ_LEN))
    .join("\n");
}

const DEFAULT_SEQS = [
  "CGAAAGGGAGAGATTAGTTT",
  "AGTCTGATTATCCCAATGCT",
  "TCATATGTTGAACTATTAAC",
  "AGATTACACTGCGTATCAG",
  "GCAAATTAAAAAGTTTATAA",
  "ATCCCTCTGATTAAACTTAT",
  "GCTGATGATTAACTACTCGT",
  "TGTCTCGGCGATTAGTGCCT",
  "ACCTGTCCTGATTACTGAG",
  "ACGGATATTACAGGCGGGTT",
  "GTTAAAATTACTGGGAATCT",
  "CAACTGCTATTAACCGTCTT",
  "GGTGTGTGATAGAGCATTAA",
  "CAGAACATACATTAGCTAAC",
  "ATTACTGGAAAATTAGAGCC",
  "GTGCACGATTAAAACTGACG",
  "TTGATTAGGTTATACCGGAT",
  "TTTCATTAACACGCCCTATG",
  "GATCATTACGTAGTAGAGCG",
  "ATTATATGATATTATACTCAA",
];

function randChoice(arr) { return arr[Math.floor(Math.random() * arr.length)]; }
function randomDNA(len) { return Array.from({length: len}, () => randChoice(BASES)).join(""); }

function initBackground(seqs) {
  const counts = {A:1,C:1,G:1,T:1};
  for (const s of seqs) for (const b of s) if (counts[b] !== undefined) counts[b]++;
  const total = Object.values(counts).reduce((a,b)=>a+b,0);
  const bg = {};
  for (const b of BASES) bg[b] = counts[b]/total;
  return bg;
}

function initPWM(k, seqs, mode="random", manualSeed="") {
  if (mode === "random") {
    return Array.from({length:k}, () => {
      const raw = BASES.map(()=>Math.random()+0.1);
      const sum = raw.reduce((a,b)=>a+b,0);
      const col = {};
      BASES.forEach((b,i)=>col[b]=raw[i]/sum);
      return col;
    });
  } else {
    const seed = manualSeed.toUpperCase().slice(0, k).padEnd(k, "A");
    return Array.from({length:k}, (_,j) => {
      const pseudo = 0.1;
      const col = {};
      const b0 = BASES.includes(seed[j]) ? seed[j] : "A";
      BASES.forEach(b => col[b] = b === b0 ? (1 - 3*pseudo) + pseudo : pseudo);
      return col;
    });
  }
}

function kmerMotifScore(seq, start, k, pwm) {
  let p = 1;
  for (let j=0;j<k;j++) {
    const b = seq[start+j];
    if (!b || !BASES.includes(b)) return 0;
    p *= (pwm[j][b] || 1e-10);
  }
  return p;
}

function kmerBgScore(seq, start, k, bg) {
  let p = 1;
  for (let j=0;j<k;j++) {
    const b = seq[start+j];
    if (!b || !BASES.includes(b)) return 0;
    p *= (bg[b] || 1e-10);
  }
  return p;
}

// MEME-style: Z[i][t] = lambda * P(kmer|motif) / (lambda*P(kmer|motif) + (1-lambda)*P(kmer|bg))
function eStep(seqs, k, pwm, bg, lambda) {
  const Z = seqs.map(seq => {
    const L = seq.length - k + 1;
    if (L <= 0) return [];
    return Array.from({length:L}, (_,t) => {
      const pm = kmerMotifScore(seq, t, k, pwm);
      const pb = kmerBgScore(seq, t, k, bg);
      const num = lambda * pm;
      const denom = num + (1 - lambda) * pb;
      return denom > 0 ? num / denom : 0;
    });
  });
  return Z;
}

function mStep(seqs, k, Z, bg, updateBg=false) {
  const pseudo = 0.1;
  const pwm = Array.from({length:k}, ()=>({A:pseudo,C:pseudo,G:pseudo,T:pseudo}));
  const bgCounts = {A:pseudo,C:pseudo,G:pseudo,T:pseudo};
  let totalZ = 0, totalPos = 0;
  seqs.forEach((seq, i) => {
    const L = seq.length - k + 1;
    for (let t=0;t<L;t++) {
      const z = Z[i][t];
      totalZ += z;
      totalPos += 1;
      for (let j=0;j<k;j++) {
        const b = seq[t+j];
        if (b && BASES.includes(b)) {
          pwm[j][b] += z;
          if (updateBg) bgCounts[b] += (1 - z);
        }
      }
    }
  });
  for (let j=0;j<k;j++) {
    const sum = BASES.reduce((a,b)=>a+pwm[j][b],0);
    BASES.forEach(b=>pwm[j][b]/=sum);
  }
  const newLambda = totalPos > 0 ? Math.min(0.99, Math.max(0.01, totalZ / totalPos)) : 0.5;
  let newBg = bg;
  if (updateBg) {
    const bgSum = BASES.reduce((a,b)=>a+bgCounts[b],0);
    newBg = {};
    BASES.forEach(b=>newBg[b]=bgCounts[b]/bgSum);
  }
  return { pwm, newLambda, newBg };
}

function logLikelihood(seqs, k, pwm, bg, lambda) {
  let ll = 0;
  for (const seq of seqs) {
    const L = seq.length - k + 1;
    if (L <= 0) continue;
    for (let t=0;t<L;t++) {
      const pm = kmerMotifScore(seq, t, k, pwm);
      const pb = kmerBgScore(seq, t, k, bg);
      const val = lambda * pm + (1-lambda) * pb;
      if (val > 0) ll += Math.log(val);
    }
  }
  return ll;
}

function ic(col) {
  let h = 0;
  for (const b of BASES) { const p = col[b]; if(p>0) h -= p*Math.log2(p); }
  return 2 - h;
}

function MotifLogo({ pwm, width }) {
  const canvasRef = useRef();
  const k = pwm.length;
  const colW = Math.floor(width / k);
  const height = 80;

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const ctx = canvas.getContext("2d");
    ctx.clearRect(0,0,canvas.width,canvas.height);
    ctx.fillStyle = "#f8f9fa";
    ctx.fillRect(0,0,canvas.width,canvas.height);
    for (let j=0;j<k;j++) {
      const col = pwm[j];
      const info = ic(col);
      const sorted = [...BASES].sort((a,b)=>col[a]-col[b]);
      let y = height;
      for (const b of sorted) {
        const h = col[b] * info * (height/2);
        const x = j * colW;
        ctx.fillStyle = BASE_COLORS[b];
        ctx.fillRect(x+1, y-h, colW-2, h);
        if (h > 8) {
          ctx.fillStyle = "#fff";
          ctx.font = `bold ${Math.min(h, colW-2)}px monospace`;
          ctx.textAlign = "center";
          ctx.textBaseline = "bottom";
          ctx.fillText(b, x + colW/2, y);
        }
        y -= h;
      }
    }
    ctx.fillStyle = "#999";
    ctx.font = "9px sans-serif";
    ctx.textAlign = "center";
    for (let j=0;j<k;j++) ctx.fillText(j+1, j*colW + colW/2, height + 10);
  }, [pwm, k, colW, height]);

  return <canvas ref={canvasRef} width={width} height={height+12}
    style={{display:"block", borderRadius:4, border:"1px solid #e0e0e0"}} />;
}

function PWMTable({ pwm }) {
  return (
    <div style={{overflowX:"auto"}}>
      <table style={{borderCollapse:"collapse", fontSize:11, fontFamily:"monospace"}}>
        <thead>
          <tr>
            <th style={{padding:"2px 6px", color:"#999"}}>Base</th>
            {pwm.map((_,j)=><th key={j} style={{padding:"2px 6px",color:"#999"}}>{j+1}</th>)}
          </tr>
        </thead>
        <tbody>
          {BASES.map(b=>(
            <tr key={b}>
              <td style={{padding:"2px 6px",color:BASE_COLORS[b],fontWeight:"bold"}}>{b}</td>
              {pwm.map((col,j)=>(
                <td key={j} style={{
                  padding:"2px 6px",
                  background:`rgba(${b==="A"?"46,204,113":b==="C"?"52,152,219":b==="G"?"243,156,18":"231,76,60"},${col[b]*0.45})`,
                  textAlign:"center"
                }}>{col[b].toFixed(3)}</td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function LLChart({ history }) {
  if (history.length < 2) return <div style={{color:"#bbb",fontSize:12}}>Run ≥2 iterations to see convergence.</div>;
  const min = Math.min(...history), max = Math.max(...history);
  const range = max - min || 1;
  const W = 320, H = 80;
  const pts = history.map((v,i)=>`${(i/(history.length-1))*W},${H-((v-min)/range)*(H-4)}`).join(" ");
  return (
    <svg width={W} height={H} style={{display:"block"}}>
      <rect width={W} height={H} fill="#f8f9fa" rx={4}/>
      <polyline points={pts} fill="none" stroke="#3498db" strokeWidth={2}/>
      {history.map((v,i)=>(
        <circle key={i} cx={(i/(history.length-1))*W} cy={H-((v-min)/range)*(H-4)} r={3} fill="#3498db"/>
      ))}
    </svg>
  );
}

function LambdaChart({ history }) {
  if (history.length < 2) return <div style={{color:"#bbb",fontSize:12}}>Run ≥2 iterations.</div>;
  const W = 320, H = 60;
  const pts = history.map((v,i)=>`${(i/(history.length-1))*W},${H-(v)*(H-4)}`).join(" ");
  return (
    <svg width={W} height={H} style={{display:"block"}}>
      <rect width={W} height={H} fill="#f8f9fa" rx={4}/>
      <line x1={0} y1={H/2} x2={W} y2={H/2} stroke="#eee" strokeDasharray="3,3"/>
      <polyline points={pts} fill="none" stroke="#9b59b6" strokeWidth={2}/>
      {history.map((v,i)=>(
        <circle key={i} cx={(i/(history.length-1))*W} cy={H-v*(H-4)} r={3} fill="#9b59b6"/>
      ))}
      <text x={2} y={10} fontSize={9} fill="#999">1.0</text>
      <text x={2} y={H-2} fontSize={9} fill="#999">0.0</text>
    </svg>
  );
}

// Inspector panel shown when user clicks a position
function PositionInspector({ info, onClose }) {
  if (!info) return null;
  const { seqIdx, pos, kmer, pMotif, pBg, zVal, lambda } = info;
  const motifContrib = lambda * pMotif;
  const bgContrib = (1 - lambda) * pBg;
  const total = motifContrib + bgContrib || 1;
  const motifPct = (motifContrib / total * 100).toFixed(1);
  const bgPct = (bgContrib / total * 100).toFixed(1);

  return (
    <div style={{
      position:"fixed", top:20, right:20, width:360,
      background:"#fff", border:"1px solid #ddd", borderRadius:8,
      boxShadow:"0 4px 20px rgba(0,0,0,0.12)", padding:16, zIndex:1000
    }}>
      <div style={{display:"flex",justifyContent:"space-between",alignItems:"center",marginBottom:12}}>
        <strong style={{fontSize:13}}>Position Inspector</strong>
        <button onClick={onClose} style={{border:"none",background:"none",cursor:"pointer",fontSize:16,color:"#999"}}>×</button>
      </div>
      <div style={{fontSize:12,marginBottom:8}}>
        <span style={{color:"#666"}}>Seq {seqIdx+1}, position {pos}</span>
        <span style={{fontFamily:"monospace",marginLeft:8,background:"#f4f4f4",padding:"1px 6px",borderRadius:3}}>{kmer}</span>
      </div>

      {/* Responsibility bar */}
      <div style={{marginBottom:12}}>
        <div style={{fontSize:11,color:"#666",marginBottom:3}}>Responsibility Z = {zVal.toFixed(4)}</div>
        <div style={{height:16,borderRadius:4,overflow:"hidden",display:"flex"}}>
          <div style={{width:`${zVal*100}%`,background:"#3498db",transition:"width 0.3s"}}/>
          <div style={{flex:1,background:"#eee"}}/>
        </div>
        <div style={{display:"flex",justifyContent:"space-between",fontSize:10,color:"#999",marginTop:2}}>
          <span>motif ← {(zVal*100).toFixed(1)}%</span>
          <span>{((1-zVal)*100).toFixed(1)}% → background</span>
        </div>
      </div>

      {/* Decomposition */}
      <div style={{fontSize:12,marginBottom:10}}>
        <div style={{marginBottom:4,color:"#444",fontWeight:600}}>Mixture decomposition</div>
        <table style={{width:"100%",borderCollapse:"collapse",fontSize:11}}>
          <thead>
            <tr style={{color:"#999"}}>
              <th style={{textAlign:"left",padding:"2px 0"}}>Component</th>
              <th style={{textAlign:"right"}}>P(kmer|model)</th>
              <th style={{textAlign:"right"}}>Contribution</th>
              <th style={{textAlign:"right"}}>Share</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td style={{color:"#3498db",padding:"3px 0"}}>Motif</td>
              <td style={{textAlign:"right",fontFamily:"monospace"}}>{pMotif.toExponential(2)}</td>
              <td style={{textAlign:"right",fontFamily:"monospace"}}>{motifContrib.toExponential(2)}</td>
              <td style={{textAlign:"right",color:"#3498db",fontWeight:600}}>{motifPct}%</td>
            </tr>
            <tr>
              <td style={{color:"#e67e22",padding:"3px 0"}}>Background</td>
              <td style={{textAlign:"right",fontFamily:"monospace"}}>{pBg.toExponential(2)}</td>
              <td style={{textAlign:"right",fontFamily:"monospace"}}>{bgContrib.toExponential(2)}</td>
              <td style={{textAlign:"right",color:"#e67e22",fontWeight:600}}>{bgPct}%</td>
            </tr>
          </tbody>
        </table>
      </div>

      {/* Per-base breakdown */}
      <div style={{fontSize:11,color:"#666",marginBottom:4,fontWeight:600}}>Per-base motif probabilities</div>
      <div style={{display:"flex",gap:2}}>
        {kmer.split("").map((b,j)=>(
          <div key={j} style={{flex:1,textAlign:"center"}}>
            <div style={{
              background:BASE_COLORS[b]||"#ccc", color:"#fff",
              borderRadius:"3px 3px 0 0", padding:"2px 0",
              fontFamily:"monospace",fontWeight:"bold",fontSize:12
            }}>{b}</div>
            <div style={{background:"#f4f4f4",padding:"2px 0",fontSize:10,borderRadius:"0 0 3px 3px"}}>
              {info.pwmProbs[j] !== undefined ? info.pwmProbs[j].toFixed(3) : "—"}
            </div>
          </div>
        ))}
      </div>
    </div>
  );
}

export default function App() {
  const [seqText, setSeqText] = useState(DEFAULT_SEQS.join("\n"));
  const [inputError, setInputError] = useState(null);

  function handleSeqChange(e) {
    const raw = e.target.value;
    const sanitized = sanitizeSeqs(raw);
    setSeqText(sanitized);
    const rawLines = raw.split("\n").length;
    const sanLines = sanitized.split("\n").filter(s=>s.length>0).length;
    if (raw !== sanitized) {
      setInputError(`Input sanitized: non-ACGT characters removed${rawLines > MAX_SEQS ? `, truncated to ${MAX_SEQS} sequences` : ""}.`);
    } else {
      setInputError(null);
    }
  }
  const [k, setK] = useState(6);
  const [initMode, setInitMode] = useState("random");
  const [manualSeed, setManualSeed] = useState("GATTAA");
  const [updateBg, setUpdateBg] = useState(false);
  const [initLambda, setInitLambda] = useState(0.05);
  const [state, setState] = useState(null);
  const [iter, setIter] = useState(0);
  const [llHistory, setLLHistory] = useState([]);
  const [lambdaHistory, setLambdaHistory] = useState([]);
  const [playing, setPlaying] = useState(false);
  const [inspector, setInspector] = useState(null);
  const playRef = useRef(false);

  const seqs = seqText.split("\n").map(s=>s.trim().toUpperCase()).filter(s=>s.length>=k);

  function initialize() {
    if (seqs.length === 0) { setInputError("No valid sequences found. Each sequence must contain at least k ACGT bases."); return; }
    try {
      const bg = initBackground(seqs);
      const pwm = initPWM(k, seqs, initMode, manualSeed);
      const lambda = initLambda;
      const Z = eStep(seqs, k, pwm, bg, lambda);
      const ll = logLikelihood(seqs, k, pwm, bg, lambda);
      setState({bg, pwm, Z, lambda});
      setIter(0);
      setLLHistory([ll]);
      setLambdaHistory([lambda]);
      setPlaying(false);
      setInspector(null);
      playRef.current = false;
      setInputError(null);
    } catch(e) {
      setInputError("Initialization failed: " + e.message);
    }
  }

  function doStep(prev) {
    if (!prev) return prev;
    try {
      const { pwm: newPWM, newLambda, newBg } = mStep(seqs, k, prev.Z, prev.bg, updateBg);
      const newZ = eStep(seqs, k, newPWM, newBg, newLambda);
      const ll = logLikelihood(seqs, k, newPWM, newBg, newLambda);
      setIter(x=>x+1);
      setLLHistory(h=>[...h, ll]);
      setLambdaHistory(h=>[...h, newLambda]);
      return {bg: newBg, pwm: newPWM, Z: newZ, lambda: newLambda};
    } catch(e) {
      setInputError("EM step failed: " + e.message);
      setPlaying(false);
      playRef.current = false;
      return prev;
    }
  }

  function stepEM() {
    setState(prev => doStep(prev));
  }

  async function autoPlay() {
    if (!state) return;
    playRef.current = true;
    setPlaying(true);
    for (let i=0;i<50;i++) {
      if (!playRef.current) break;
      await new Promise(r=>setTimeout(r,300));
      if (!playRef.current) break;
      setState(prev => doStep(prev));
    }
    playRef.current = false;
    setPlaying(false);
  }

  function stopPlay() { playRef.current = false; setPlaying(false); }

  function handlePosClick(seqIdx, pos) {
    if (!state) return;
    const seq = seqs[seqIdx];
    const kmer = seq.slice(pos, pos+k);
    if (kmer.length < k) return;
    const pMotif = kmerMotifScore(seq, pos, k, state.pwm);
    const pBg = kmerBgScore(seq, pos, k, state.bg);
    const zVal = state.Z[seqIdx]?.[pos] ?? 0;
    const pwmProbs = kmer.split("").map((b,j) => state.pwm[j]?.[b] ?? 0);
    setInspector({seqIdx, pos, kmer, pMotif, pBg, zVal, lambda: state.lambda, pwmProbs});
  }

  const s = {
    fontFamily: "system-ui, sans-serif",
    maxWidth: 960,
    margin: "0 auto",
    padding: 24,
    color: "#222",
  };

  return (
    <div style={s}>
      <h2 style={{margin:"0 0 4px", fontWeight:700, letterSpacing:-0.5}}>EM Motif Finder</h2>
      <p style={{color:"#666", margin:"0 0 20px", fontSize:13}}>
        Simplified MEME EM — click any nucleotide in the Z-matrix to inspect its motif/background probabilities.
      </p>

      {/* Controls */}
      <div style={{display:"flex", gap:16, flexWrap:"wrap", marginBottom:16, alignItems:"flex-start"}}>
        <div style={{flex:"1 1 300px"}}>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:4}}>DNA Sequences (one per line)</label>
          <textarea value={seqText} onChange={handleSeqChange} rows={8}
            style={{width:"100%",fontFamily:"monospace",fontSize:12,padding:8,border:`1px solid ${inputError?"#e74c3c":"#ddd"}`,borderRadius:4,resize:"vertical",boxSizing:"border-box"}}/>
          {inputError && (
            <div style={{fontSize:11,color:"#e74c3c",marginTop:3}}>{inputError}</div>
          )}
          <div style={{fontSize:10,color:"#bbb",marginTop:2}}>
            Max {MAX_SEQS} sequences · max {MAX_SEQ_LEN} bases each · ACGT only
          </div>
          <button onClick={()=>setSeqText(Array.from({length:8},()=>randomDNA(16)).join("\n"))}
            style={{marginTop:4,fontSize:11,padding:"2px 8px",cursor:"pointer",border:"1px solid #ccc",borderRadius:3,background:"#fff"}}>
            Random sequences
          </button>
        </div>
        <div style={{display:"flex",flexDirection:"column",gap:10,minWidth:180}}>
          <div>
            <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Motif width (k)</label>
            <input type="number" min={2} max={20} value={k} onChange={e=>setK(Number(e.target.value))}
              style={{width:60,padding:"4px 6px",border:"1px solid #ddd",borderRadius:4,fontSize:13}}/>
          </div>
          <div>
            <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Background model</label>
            <label style={{display:"flex",alignItems:"center",gap:6,fontSize:13,cursor:"pointer"}}>
              <input type="checkbox" checked={updateBg} onChange={e=>setUpdateBg(e.target.checked)}/>
              Evolve with EM
            </label>
          </div>
          <div>
            <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Initial λ (0–1)</label>
            <div style={{display:"flex",alignItems:"center",gap:6}}>
              <input type="range" min={0.01} max={0.99} step={0.01} value={initLambda}
                onChange={e=>setInitLambda(Number(e.target.value))}
                style={{width:100}}/>
              <span style={{fontFamily:"monospace",fontSize:13,minWidth:36}}>{initLambda.toFixed(2)}</span>
            </div>
          </div>
          <div>
            <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Initialization</label>
            <select value={initMode} onChange={e=>setInitMode(e.target.value)}
              style={{padding:"4px 6px",border:"1px solid #ddd",borderRadius:4,fontSize:13}}>
              <option value="random">Random</option>
              <option value="manual">Manual seed</option>
            </select>
          </div>
          {initMode === "manual" && (
            <div>
              <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>
                Seed k-mer (first {k} bases used)
              </label>
              <input
                type="text"
                value={manualSeed}
                onChange={e=>setManualSeed(e.target.value.toUpperCase().replace(/[^ACGT]/g,""))}
                maxLength={20}
                placeholder={`e.g. GATTAA`}
                style={{
                  width:"100%", fontFamily:"monospace", fontSize:13,
                  padding:"4px 6px", border:"1px solid #ddd", borderRadius:4,
                  boxSizing:"border-box",
                  borderColor: manualSeed.length >= k ? "#2ecc71" : "#f39c12"
                }}
              />
              <div style={{fontSize:10,color: manualSeed.length >= k ? "#2ecc71" : "#e67e22", marginTop:2}}>
                {manualSeed.length >= k
                  ? `Using: ${manualSeed.slice(0,k)}`
                  : `Need ${k - manualSeed.length} more base${k - manualSeed.length !== 1 ? "s" : ""}`}
              </div>
            </div>
          )}
          <button onClick={initialize}
            style={{padding:"8px 16px",background:"#222",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
            Initialize
          </button>
          {state && <>
            <button onClick={stepEM} disabled={playing}
              style={{padding:"8px 16px",background:"#3498db",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
              Step (iter {iter})
            </button>
            {!playing
              ? <button onClick={autoPlay}
                  style={{padding:"6px 16px",background:"#2ecc71",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontSize:12}}>
                  ▶ Auto-play
                </button>
              : <button onClick={stopPlay}
                  style={{padding:"6px 16px",background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontSize:12}}>
                  ■ Stop
                </button>
            }
          </>}
        </div>

        {/* Lambda display */}
        {state && (
          <div style={{
            background:"#faf7ff", border:"1px solid #e0d6f5", borderRadius:8,
            padding:"12px 16px", minWidth:200, alignSelf:"flex-start"
          }}>
            <div style={{fontSize:12,color:"#666",marginBottom:6,fontWeight:600}}>λ — Mixture Parameter</div>
            <div style={{display:"flex",gap:16,alignItems:"center",marginBottom:8}}>
              <div style={{textAlign:"center"}}>
                <div style={{fontSize:22,fontWeight:700,color:"#9b59b6",fontFamily:"monospace"}}>
                  {state.lambda.toFixed(4)}
                </div>
                <div style={{fontSize:10,color:"#9b59b6"}}>P(motif)</div>
              </div>
              <div style={{textAlign:"center"}}>
                <div style={{fontSize:22,fontWeight:700,color:"#e67e22",fontFamily:"monospace"}}>
                  {(1-state.lambda).toFixed(4)}
                </div>
                <div style={{fontSize:10,color:"#e67e22"}}>P(background)</div>
              </div>
            </div>
            {/* lambda bar */}
            <div style={{height:10,borderRadius:5,overflow:"hidden",display:"flex",marginBottom:4}}>
              <div style={{width:`${state.lambda*100}%`,background:"#9b59b6",transition:"width 0.4s"}}/>
              <div style={{flex:1,background:"#e67e22"}}/>
            </div>
            <div style={{fontSize:10,color:"#999"}}>
              Each k-mer is {(state.lambda*100).toFixed(1)}% likely to be a motif occurrence
            </div>
          </div>
        )}
      </div>

      {!state && (
        <div style={{textAlign:"center",color:"#bbb",padding:"40px 0",border:"1px dashed #ddd",borderRadius:8}}>
          Set parameters and click <strong>Initialize</strong> to begin.
        </div>
      )}

      {state && (
        <div style={{display:"flex",gap:24,flexWrap:"wrap"}}>
          {/* Left: sequences + Z matrix */}
          <div style={{flex:"1 1 300px"}}>
            <h4 style={{margin:"0 0 4px",fontSize:13,color:"#444"}}>Z-matrix — click any base to inspect</h4>
            <p style={{fontSize:11,color:"#999",margin:"0 0 8px"}}>
              Highlighted = most likely motif start. Color intensity = responsibility Z.
            </p>
            <div style={{fontFamily:"monospace",fontSize:11}}>
              {seqs.map((seq,i)=>{
                const zrow = state.Z[i] || [];
                const best = zrow.indexOf(Math.max(...zrow));
                return (
                  <div key={i} style={{marginBottom:8}}>
                    <div style={{color:"#999",marginBottom:1,fontSize:10}}>seq {i+1}</div>
                    <div style={{display:"flex",gap:1,flexWrap:"wrap"}}>
                      {seq.split("").map((b,t)=>{
                        const zval = zrow[t] ?? 0;
                        const isClickable = t <= seq.length - k;
                        const isHighlight = t === best;
                        const isSel = inspector && inspector.seqIdx===i && inspector.pos===t;
                        return (
                          <span key={t}
                            title={isClickable ? `Click to inspect k-mer at pos ${t}` : b}
                            onClick={isClickable ? ()=>handlePosClick(i,t) : undefined}
                            style={{
                              display:"inline-block",
                              width:14,height:18,lineHeight:"18px",textAlign:"center",
                              background: isSel ? "#222" : isHighlight ? BASE_COLORS[b]
                                : `rgba(${b==="A"?"46,204,113":b==="C"?"52,152,219":b==="G"?"243,156,18":"231,76,60"},${Math.max(0.05,zval*2)})`,
                              color: isSel ? "#fff" : isHighlight ? "#fff" : "#333",
                              borderRadius:2,
                              fontWeight: isHighlight||isSel ? "bold" : "normal",
                              fontSize:10,
                              cursor: isClickable ? "pointer" : "default",
                              outline: isSel ? "2px solid #222" : "none",
                            }}>
                            {b}
                          </span>
                        );
                      })}
                    </div>
                    <div style={{display:"flex",gap:1,marginTop:2,flexWrap:"wrap"}}>
                      {zrow.map((z,t)=>(
                        <span key={t} style={{
                          display:"inline-block",width:14,height:4,
                          background:`rgba(52,152,219,${z})`,borderRadius:1
                        }}/>
                      ))}
                    </div>
                  </div>
                );
              })}
            </div>

          </div>

          {/* Right: logo + PWM + charts */}
          <div style={{flex:"1 1 320px"}}>
            <h4 style={{margin:"0 0 8px",fontSize:13,color:"#444"}}>Motif logo — Iteration {iter}</h4>
            <MotifLogo pwm={state.pwm} width={Math.max(200, k*36)} />

            <h4 style={{margin:"16px 0 8px",fontSize:13,color:"#444"}}>Position weight matrix (PWM)</h4>
            <PWMTable pwm={state.pwm} />

            <h4 style={{margin:"16px 0 6px",fontSize:13,color:"#444"}}>Background model {updateBg ? "" : "(fixed)"}</h4>
            <div style={{display:"flex",gap:12}}>
              {BASES.map(b=>(
                <div key={b} style={{textAlign:"center"}}>
                  <div style={{color:BASE_COLORS[b],fontWeight:"bold",fontFamily:"monospace"}}>{b}</div>
                  <div style={{fontSize:12}}>{state.bg[b].toFixed(3)}</div>
                </div>
              ))}
            </div>

            <h4 style={{margin:"16px 0 6px",fontSize:13,color:"#444"}}>λ convergence</h4>
            <LambdaChart history={lambdaHistory} />

            <h4 style={{margin:"12px 0 6px",fontSize:13,color:"#444"}}>Log-likelihood convergence</h4>
            <LLChart history={llHistory} />
            {llHistory.length > 0 && (
              <div style={{fontSize:11,color:"#999",marginTop:4}}>
                LL: {llHistory[llHistory.length-1].toFixed(3)} · λ: {state.lambda.toFixed(4)}
              </div>
            )}
          </div>
        </div>
      )}

      <PositionInspector info={inspector} onClose={()=>setInspector(null)} />
    </div>
  );
}
