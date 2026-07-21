import { useState, useRef } from "react";

const MAX_LEN = 30;
const BASE_COLORS = { A:"#2ecc71", C:"#3498db", G:"#f39c12", T:"#e74c3c", $:"#9b59b6" };

function sanitize(s){ return s.toUpperCase().replace(/[^ACGT]/g,"").slice(0,MAX_LEN); }

function charColor(c){ return BASE_COLORS[c]||"#888"; }

// ── BWT construction ─────────────────────────────────────────────────────────
function buildBWT(genome){
  const s = genome + "$";
  const n = s.length;
  const rotations = Array.from({length:n},(_,i)=>s.slice(i)+s.slice(0,i));
  const sorted = [...rotations].sort();
  const bwt = sorted.map(r=>r[n-1]).join("");
  const saIdx = sorted.map(r=>rotations.indexOf(r));
  return { s, n, rotations, sorted, bwt, saIdx };
}

// ── LF mapping tables ────────────────────────────────────────────────────────
function buildLFTables(bwt){
  const n = bwt.length;
  const alpha = ["$","A","C","G","T"];
  const counts = {};
  alpha.forEach(c=>counts[c]=0);
  for(const c of bwt) counts[c]=(counts[c]||0)+1;
  const C = {};
  let cum=0;
  for(const c of alpha){ C[c]=cum; cum+=counts[c]||0; }
  const Occ={};
  alpha.forEach(c=>{ Occ[c]=Array(n+1).fill(0); });
  for(let i=0;i<n;i++) for(const c of alpha) Occ[c][i+1]=Occ[c][i]+(bwt[i]===c?1:0);
  function LF(i){ const c=bwt[i]; return C[c]+Occ[c][i]; }
  return { C, Occ, LF, alpha };
}

// ── Reconstruct genome from BWT ──────────────────────────────────────────────
function reconstructSteps(bwt){
  const {LF} = buildLFTables(bwt);
  const n=bwt.length;
  const steps=[];
  let i=0;
  let result="";
  for(let k=0;k<n;k++){
    const c=bwt[i];
    const next=LF(i);
    steps.push({ lRow:i, fRow:next, char:c, resultSoFar:c+result, description:`L[${i}]='${c}' → F[${next}] (prepend '${c}')` });
    result=c+result;
    i=next;
    if(c==="$") break;
  }
  return steps;
}

// ── Backward search steps ────────────────────────────────────────────────────
function backwardSearchSteps(bwt, pattern){
  const {C,Occ,alpha} = buildLFTables(bwt);
  const n=bwt.length;
  const steps=[];
  let top=0, bot=n;
  for(let k=pattern.length-1;k>=0;k--){
    const c=pattern[k];
    const prevTop=top, prevBot=bot;
    if(!alpha.includes(c)){ steps.push({char:c,top,bot,prevTop,prevBot,valid:false,done:true,noMatch:true}); break; }
    top=C[c]+Occ[c][top];
    bot=C[c]+Occ[c][bot];
    const found=top<bot;
    steps.push({
      char:c, top, bot, prevTop, prevBot, valid:found,
      done:!found||k===0,
      description:`char='${c}': top=${top}, bot=${bot} → ${found?`${bot-top} match(es)`:"no match"}`,
    });
    if(!found) break;
  }
  return steps;
}

// ── Char display ─────────────────────────────────────────────────────────────
function Ch({c, bold, bg, dim}){
  return <span style={{
    color: dim?"#ddd":charColor(c),
    fontWeight: bold?"bold":"normal",
    background: bg||"transparent",
    borderRadius:2, padding:"0 1px",
    fontFamily:"monospace",
  }}>{c}</span>;
}

// ── Algorithm panel ──────────────────────────────────────────────────────────
function AlgoPanel({tab}){
  const [open,setOpen]=useState(false);
  const content={
    build:(
      <>
        <p style={{margin:"0 0 8px",color:"#555"}}><strong>BWT Construction</strong> — append $ (sentinel, lexicographically smallest), form all n rotations, sort them. The BWT is the last column of the sorted matrix.</p>
        <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
          <div>1. Form string T = genome + "$"</div>
          <div>2. Build all n rotations: T[i..n]+T[0..i-1]</div>
          <div>3. Sort rotations lexicographically → matrix M</div>
          <div>4. BWT = last column of M</div>
          <div>5. F = first column of M (sorted T chars)</div>
        </div>
        <p style={{margin:0,color:"#555"}}>The BWT clusters similar contexts together, enabling efficient compression and indexing.</p>
      </>
    ),
    reconstruct:(
      <>
        <p style={{margin:"0 0 8px",color:"#555"}}><strong>LF Mapping (reconstruction)</strong> — the i-th occurrence of character c in L corresponds to the i-th occurrence of c in F. This lets us walk backwards through the genome.</p>
        <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
          <div style={{marginBottom:4}}>LF(i) = C[L[i]] + Occ[L[i]][i]</div>
          <div>C[c]   = # chars in BWT lex. smaller than c</div>
          <div>Occ[c][i] = # of c in BWT[0..i-1]</div>
          <div style={{marginTop:4}}>Start at row of $ in L.</div>
          <div>At each step: prepend L[i], jump to LF(i).</div>
          <div>Stop when $ is prepended.</div>
        </div>
      </>
    ),
    search:(
      <>
        <p style={{margin:"0 0 8px",color:"#555"}}><strong>Backward Search</strong> — find all occurrences of a pattern P in the genome using the BWT index. Process P right-to-left, maintaining a suffix array interval [top, bot).</p>
        <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
          <div>top = 0, bot = n</div>
          <div>For k = |P|-1 downto 0:</div>
          <div style={{paddingLeft:16}}>c = P[k]</div>
          <div style={{paddingLeft:16}}>top = C[c] + Occ[c][top]</div>
          <div style={{paddingLeft:16}}>bot = C[c] + Occ[c][bot]</div>
          <div style={{paddingLeft:16}}>if top &ge; bot: no match, stop</div>
          <div>Matches = bot - top (at SA rows [top..bot))</div>
        </div>
      </>
    ),
  };
  const labels={build:"BWT Construction",reconstruct:"LF Mapping - Reconstruction",search:"Backward Search - Pattern Matching"};
  return (
    <div style={{border:"1px solid #e8e8e8",borderRadius:6,overflow:"hidden",marginBottom:12}}>
      <button onClick={()=>setOpen(o=>!o)} style={{width:"100%",textAlign:"left",padding:"8px 12px",background:"#fafafa",border:"none",cursor:"pointer",display:"flex",justifyContent:"space-between",alignItems:"center",fontSize:13,color:"#444",fontWeight:600}}>
        <span>{labels[tab]} - algorithm</span>
        <span style={{fontSize:11,color:"#aaa"}}>{open?"hide":"show"}</span>
      </button>
      {open&&<div style={{padding:"12px 16px",background:"#fff",fontSize:12,lineHeight:1.8}}>{content[tab]}</div>}
    </div>
  );
}

// ── Tab: Build BWT ───────────────────────────────────────────────────────────
function BuildTab(){
  const [genome,setGenome]=useState("ACGTACGT");
  const [phase,setPhase]=useState("idle");
  const [step,setStep]=useState(0);
  const [playing,setPlaying]=useState(false);
  const playRef=useRef(false);
  const [err,setErr]=useState(null);

  const bwtData = phase!=="idle" ? buildBWT(genome) : null;
  const {s,n,rotations,sorted,bwt,saIdx} = bwtData||{};

  function start(){
    if(!genome){setErr("Enter a genome.");return;}
    setErr(null); setPhase("rotations"); setStep(0); stopPlay();
  }

  function advance(){
    if(phase==="rotations"){
      if(step<n-1) setStep(s=>s+1);
      else{ setPhase("sorted"); setStep(0); }
    } else if(phase==="sorted"){
      if(step<n-1) setStep(s=>s+1);
      else setPhase("done");
    }
  }

  async function autoPlay(){
    playRef.current=true; setPlaying(true);
    let ph=phase, st=step;
    const delay=Math.max(120,400-n*10);
    while(playRef.current){
      await new Promise(r=>setTimeout(r,delay));
      if(!playRef.current) break;
      if(ph==="rotations"){
        if(st<n-1){st++;setStep(st);}
        else{ph="sorted";st=0;setPhase("sorted");setStep(0);}
      } else if(ph==="sorted"){
        if(st<n-1){st++;setStep(st);}
        else{setPhase("done");break;}
      } else break;
    }
    playRef.current=false; setPlaying(false);
  }
  function stopPlay(){playRef.current=false;setPlaying(false);}

  const visibleRotations = phase==="rotations" ? rotations?.slice(0,step+1) : rotations;
  const cellW=16;

  return (
    <div>
      <AlgoPanel tab="build"/>
      <div style={{display:"flex",gap:12,marginBottom:14,alignItems:"flex-end",flexWrap:"wrap"}}>
        <div>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Genome (max {MAX_LEN}bp)</label>
          <input value={genome} onChange={e=>{setGenome(sanitize(e.target.value));setPhase("idle");}}
            style={{fontFamily:"monospace",fontSize:14,padding:"5px 8px",border:"1px solid #ddd",borderRadius:4,letterSpacing:2,width:280}}/>
          <span style={{fontSize:10,color:"#bbb",marginLeft:6}}>{genome.length}bp</span>
        </div>
        <button onClick={start} style={{padding:"7px 14px",background:"#222",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
          {phase==="idle"?"Build BWT":"Restart"}
        </button>
        {err&&<span style={{fontSize:11,color:"#e74c3c"}}>{err}</span>}
      </div>

      {phase!=="idle"&&(
        <>
          <div style={{display:"flex",gap:8,marginBottom:12,alignItems:"center"}}>
            <button onClick={advance} disabled={playing||phase==="done"}
              style={{padding:"5px 12px",fontSize:12,background:playing||phase==="done"?"#ccc":"#3498db",color:"#fff",border:"none",borderRadius:4,cursor:playing||phase==="done"?"default":"pointer",fontWeight:600}}>
              Step
            </button>
            {!playing
              ?<button onClick={autoPlay} disabled={phase==="done"}
                  style={{padding:"5px 12px",fontSize:12,background:phase==="done"?"#ccc":"#2ecc71",color:"#fff",border:"none",borderRadius:4,cursor:phase==="done"?"default":"pointer"}}>Auto</button>
              :<button onClick={stopPlay} style={{padding:"5px 12px",fontSize:12,background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer"}}>Stop</button>
            }
            <span style={{fontSize:12,color:"#888"}}>
              {phase==="rotations"?`Building rotations: ${step+1}/${n}`:phase==="sorted"?`Sorting: ${step+1}/${n}`:"Complete"}
            </span>
          </div>

          {phase==="done"&&(
            <div style={{marginBottom:14,padding:"10px 14px",background:"#f8f0ff",border:"1px solid #d0a0f0",borderRadius:6}}>
              <div style={{fontSize:12,color:"#666",marginBottom:4,fontWeight:600}}>BWT (last column)</div>
              <div style={{fontFamily:"monospace",fontSize:18,letterSpacing:3}}>
                {bwt.split("").map((c,i)=><Ch key={i} c={c} bold/>)}
              </div>
            </div>
          )}

          <div style={{overflowX:"auto"}}>
            <div style={{display:"inline-block"}}>
              <div style={{display:"flex",marginBottom:2}}>
                <div style={{width:32,fontSize:10,color:"#bbb",textAlign:"right",paddingRight:4}}>#</div>
                {Array.from({length:n},(_,j)=>(
                  <div key={j} style={{width:cellW,textAlign:"center",fontSize:9,color:"#ccc"}}>{j}</div>
                ))}
              </div>

              {phase==="rotations"&&visibleRotations?.map((rot,i)=>(
                <div key={i} style={{display:"flex",alignItems:"center",marginBottom:1}}>
                  <div style={{width:32,textAlign:"right",paddingRight:4,fontSize:10,color:"#bbb"}}>{i}</div>
                  {rot.split("").map((c,j)=>(
                    <div key={j} style={{width:cellW,textAlign:"center",fontFamily:"monospace",fontSize:12,
                      background:i===step&&j===rot.length-1?"#fff3cd":"transparent",borderRadius:2}}>
                      <Ch c={c} bold={i===step}/>
                    </div>
                  ))}
                </div>
              ))}

              {(phase==="sorted"||phase==="done")&&sorted?.map((rot,i)=>{
                const show=phase==="done"||(i<=step);
                return (
                  <div key={i} style={{display:"flex",alignItems:"center",marginBottom:1,
                    background:i===step&&phase==="sorted"?"#f0f8ff":"transparent",borderRadius:3}}>
                    <div style={{width:32,textAlign:"right",paddingRight:4,fontSize:10,color:"#bbb"}}>{i}</div>
                    {rot.split("").map((c,j)=>(
                      <div key={j} style={{width:cellW,textAlign:"center",fontFamily:"monospace",fontSize:12,
                        background:(j===0||j===n-1)&&show?"rgba(52,152,219,0.08)":"transparent",
                        opacity:show?1:0.15,borderRadius:2}}>
                        <Ch c={c} bold={j===0||j===n-1}/>
                      </div>
                    ))}
                    {phase==="done"&&(
                      <div style={{width:20,marginLeft:4}}><Ch c={rot[n-1]} bold/></div>
                    )}
                  </div>
                );
              })}

              {(phase==="sorted"||phase==="done")&&(
                <div style={{display:"flex",marginTop:4}}>
                  <div style={{width:32}}/>
                  <div style={{width:cellW,textAlign:"center",fontSize:10,color:"#3498db",fontWeight:"bold"}}>F</div>
                  {Array.from({length:n-2}).map((_,i)=><div key={i} style={{width:cellW}}/>)}
                  <div style={{width:cellW,textAlign:"center",fontSize:10,color:"#9b59b6",fontWeight:"bold"}}>L</div>
                </div>
              )}
            </div>
          </div>
        </>
      )}
    </div>
  );
}

// ── Tab: Reconstruct ─────────────────────────────────────────────────────────
function ReconstructTab(){
  const [genome,setGenome]=useState("ACGTACGT");
  const [ready,setReady]=useState(false);
  const [steps,setSteps]=useState([]);
  const [cur,setCur]=useState(-1);
  const [playing,setPlaying]=useState(false);
  const playRef=useRef(false);
  const [bwtStr,setBwtStr]=useState("");

  function build(){
    const {bwt}=buildBWT(genome);
    setBwtStr(bwt);
    setSteps(reconstructSteps(bwt));
    setReady(true); setCur(-1); stopPlay();
  }

  function doStep(){ setCur(c=>Math.min(c+1,steps.length-1)); }
  async function autoPlay(){
    playRef.current=true; setPlaying(true);
    for(let i=cur+1;i<steps.length;i++){
      if(!playRef.current) break;
      setCur(i);
      await new Promise(r=>setTimeout(r,700));
    }
    playRef.current=false; setPlaying(false);
  }
  function stopPlay(){playRef.current=false;setPlaying(false);}

  const curStep=cur>=0?steps[cur]:null;
  const done=cur===steps.length-1&&steps.length>0;
  const {LF}=ready?buildLFTables(bwtStr):{};
  const fCol=bwtStr?[...bwtStr].sort().join(""):"";

  return (
    <div>
      <AlgoPanel tab="reconstruct"/>
      <div style={{display:"flex",gap:12,marginBottom:14,alignItems:"flex-end",flexWrap:"wrap"}}>
        <div>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Genome (max {MAX_LEN}bp)</label>
          <input value={genome} onChange={e=>{setGenome(sanitize(e.target.value));setReady(false);}}
            style={{fontFamily:"monospace",fontSize:14,padding:"5px 8px",border:"1px solid #ddd",borderRadius:4,letterSpacing:2,width:280}}/>
        </div>
        <button onClick={build} style={{padding:"7px 14px",background:"#222",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
          {ready?"Restart":"Compute BWT and Reconstruct"}
        </button>
      </div>

      {ready&&(
        <>
          <div style={{display:"flex",gap:8,marginBottom:12,alignItems:"center"}}>
            <button onClick={()=>{setCur(-1);stopPlay();}} style={{padding:"5px 10px",fontSize:12,border:"1px solid #ddd",borderRadius:4,background:"#fff",cursor:"pointer"}}>Reset</button>
            <button onClick={doStep} disabled={playing||done}
              style={{padding:"5px 12px",fontSize:12,background:done||playing?"#ccc":"#3498db",color:"#fff",border:"none",borderRadius:4,cursor:done||playing?"default":"pointer",fontWeight:600}}>
              Step
            </button>
            {!playing
              ?<button onClick={autoPlay} disabled={done}
                  style={{padding:"5px 12px",fontSize:12,background:done?"#ccc":"#2ecc71",color:"#fff",border:"none",borderRadius:4,cursor:done?"default":"pointer"}}>Auto</button>
              :<button onClick={stopPlay} style={{padding:"5px 12px",fontSize:12,background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer"}}>Stop</button>
            }
            <span style={{fontSize:11,color:"#888"}}>Step {Math.max(0,cur+1)} / {steps.length}</span>
          </div>

          {curStep&&(
            <div style={{marginBottom:10,padding:"8px 12px",background:"#fff8e1",border:"1px solid #f39c12",borderRadius:6,fontSize:13,color:"#555"}}>
              <strong>Step {cur+1}:</strong> {curStep.description}
            </div>
          )}

          <div style={{overflowX:"auto",marginBottom:12}}>
            <table style={{borderCollapse:"collapse",fontFamily:"monospace",fontSize:12}}>
              <thead>
                <tr>
                  <th style={{padding:"3px 10px",color:"#999",fontWeight:"normal",textAlign:"center",borderBottom:"1px solid #eee"}}>row</th>
                  <th style={{padding:"3px 10px",color:"#9b59b6",fontWeight:"bold",textAlign:"center",borderBottom:"1px solid #eee"}}>L</th>
                  <th style={{padding:"3px 10px",color:"#3498db",fontWeight:"bold",textAlign:"center",borderBottom:"1px solid #eee"}}>F</th>
                  <th style={{padding:"3px 10px",color:"#999",fontWeight:"normal",textAlign:"center",borderBottom:"1px solid #eee"}}>LF(row)</th>
                </tr>
              </thead>
              <tbody>
                {bwtStr.split("").map((lc,i)=>{
                  const fc=fCol[i];
                  const lfVal=LF(i);
                  const isActive=curStep&&i===curStep.lRow;
                  return (
                    <tr key={i} style={{background:isActive?"#fff3cd":"transparent"}}>
                      <td style={{padding:"2px 10px",textAlign:"center",color:"#bbb"}}>{i}</td>
                      <td style={{padding:"2px 10px",textAlign:"center"}}><Ch c={lc} bold={isActive}/></td>
                      <td style={{padding:"2px 10px",textAlign:"center"}}><Ch c={fc} bold={isActive}/></td>
                      <td style={{padding:"2px 10px",textAlign:"center",color:isActive?"#e74c3c":"#888",fontWeight:isActive?"bold":"normal"}}>{lfVal}</td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>

          {cur>=0&&(
            <div style={{padding:"10px 14px",background:"#f8f0ff",border:"1px solid #d0a0f0",borderRadius:6}}>
              <div style={{fontSize:11,color:"#666",marginBottom:4,fontWeight:600}}>
                {done?"Reconstructed genome":"Reconstructing..."}
              </div>
              <div style={{fontFamily:"monospace",fontSize:18,letterSpacing:3}}>
                {(curStep?.resultSoFar||"").split("").map((c,i)=><Ch key={i} c={c} bold/>)}
              </div>
              {done&&<div style={{fontSize:11,color:"#888",marginTop:4}}>Remove trailing $ to get original genome.</div>}
            </div>
          )}
        </>
      )}
    </div>
  );
}

// ── Tab: Search ──────────────────────────────────────────────────────────────
function SearchTab(){
  const [genome,setGenome]=useState("ACGTACGT");
  const [pattern,setPattern]=useState("ACG");
  const [ready,setReady]=useState(false);
  const [steps,setSteps]=useState([]);
  const [cur,setCur]=useState(-1);
  const [playing,setPlaying]=useState(false);
  const playRef=useRef(false);
  const [bwtStr,setBwtStr]=useState("");
  const [saIdx,setSaIdx]=useState([]);

  function build(){
    const d=buildBWT(genome);
    setBwtStr(d.bwt); setSaIdx(d.saIdx);
    setSteps(backwardSearchSteps(d.bwt, pattern));
    setReady(true); setCur(-1); stopPlay();
  }

  function doStep(){ setCur(c=>Math.min(c+1,steps.length-1)); }
  async function autoPlay(){
    playRef.current=true; setPlaying(true);
    for(let i=cur+1;i<steps.length;i++){
      if(!playRef.current) break;
      setCur(i);
      await new Promise(r=>setTimeout(r,700));
    }
    playRef.current=false; setPlaying(false);
  }
  function stopPlay(){playRef.current=false;setPlaying(false);}

  const curStep=cur>=0?steps[cur]:null;
  const done=cur===steps.length-1&&steps.length>0;
  const {C,Occ}=ready?buildLFTables(bwtStr):{};
  const fCol=bwtStr?[...bwtStr].sort().join(""):"";

  const finalStep=done?steps[steps.length-1]:null;
  const matchCount=finalStep&&finalStep.valid?(finalStep.bot-finalStep.top):0;
  const matchPositions=done&&finalStep?.valid
    ? Array.from({length:finalStep.bot-finalStep.top},(_,i)=>saIdx[finalStep.top+i]).sort((a,b)=>a-b)
    : [];

  return (
    <div>
      <AlgoPanel tab="search"/>
      <div style={{display:"flex",gap:12,marginBottom:14,alignItems:"flex-end",flexWrap:"wrap"}}>
        <div>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Genome (max {MAX_LEN}bp)</label>
          <input value={genome} onChange={e=>{setGenome(sanitize(e.target.value));setReady(false);}}
            style={{fontFamily:"monospace",fontSize:14,padding:"5px 8px",border:"1px solid #ddd",borderRadius:4,letterSpacing:2,width:240}}/>
        </div>
        <div>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Pattern (max 10bp)</label>
          <input value={pattern} onChange={e=>{setPattern(sanitize(e.target.value).slice(0,10));setReady(false);}}
            style={{fontFamily:"monospace",fontSize:14,padding:"5px 8px",border:"1px solid #ddd",borderRadius:4,letterSpacing:2,width:120}}/>
        </div>
        <button onClick={build} style={{padding:"7px 14px",background:"#222",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
          {ready?"Restart":"Search"}
        </button>
      </div>

      {ready&&(
        <>
          <div style={{marginBottom:12}}>
            <div style={{fontSize:11,color:"#666",marginBottom:2,fontWeight:600}}>Genome</div>
            <div style={{fontFamily:"monospace",fontSize:15,letterSpacing:2}}>
              {genome.split("").map((c,i)=>{
                const inMatch=done&&matchPositions.some(p=>i>=p&&i<p+pattern.length);
                return <span key={i} style={{
                  color:charColor(c), fontWeight:"bold",
                  background:inMatch?"#fff3cd":"transparent",
                  borderRadius:2, padding:"0 1px",
                  outline:inMatch?"2px solid #f39c12":"none",
                }}>{c}</span>;
              })}
            </div>
          </div>

          <div style={{display:"flex",gap:8,marginBottom:12,alignItems:"center"}}>
            <button onClick={()=>{setCur(-1);stopPlay();}} style={{padding:"5px 10px",fontSize:12,border:"1px solid #ddd",borderRadius:4,background:"#fff",cursor:"pointer"}}>Reset</button>
            <button onClick={doStep} disabled={playing||done}
              style={{padding:"5px 12px",fontSize:12,background:done||playing?"#ccc":"#3498db",color:"#fff",border:"none",borderRadius:4,cursor:done||playing?"default":"pointer",fontWeight:600}}>
              Step
            </button>
            {!playing
              ?<button onClick={autoPlay} disabled={done}
                  style={{padding:"5px 12px",fontSize:12,background:done?"#ccc":"#2ecc71",color:"#fff",border:"none",borderRadius:4,cursor:done?"default":"pointer"}}>Auto</button>
              :<button onClick={stopPlay} style={{padding:"5px 12px",fontSize:12,background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer"}}>Stop</button>
            }
            <span style={{fontSize:11,color:"#888"}}>Step {Math.max(0,cur+1)} / {steps.length}</span>
          </div>

          <div style={{marginBottom:10}}>
            <div style={{fontSize:11,color:"#666",marginBottom:2,fontWeight:600}}>Pattern (processing right to left)</div>
            <div style={{fontFamily:"monospace",fontSize:15,letterSpacing:2}}>
              {pattern.split("").map((c,i)=>{
                const active=cur>=0&&i===pattern.length-1-cur;
                const pending=cur>=0&&i<pattern.length-1-cur;
                return <span key={i} style={{
                  color:charColor(c), fontWeight:"bold",
                  background:active?"#fff3cd":"transparent",
                  borderRadius:2, padding:"0 2px",
                  opacity:pending?0.3:1,
                  outline:active?"2px solid #f39c12":"none",
                }}>{c}</span>;
              })}
            </div>
          </div>

          {curStep&&(
            <div style={{marginBottom:10,padding:"8px 12px",background:"#fff8e1",border:"1px solid #f39c12",borderRadius:6,fontSize:13,color:"#555"}}>
              <strong>Step {cur+1}:</strong> {curStep.description}
            </div>
          )}

          {cur>=0&&(
            <div style={{marginBottom:12,display:"flex",gap:8,flexWrap:"wrap"}}>
              {steps.slice(0,cur+1).map((st,i)=>(
                <div key={i} style={{
                  padding:"6px 10px",borderRadius:5,
                  border:`1px solid ${st.valid?"#2ecc71":"#e74c3c"}`,
                  background:i===cur?"#f8fff8":"#fafafa",
                  fontSize:12,fontFamily:"monospace",
                }}>
                  <span style={{fontWeight:"bold",color:charColor(st.char)}}>{st.char}</span>
                  <span style={{color:"#888",marginLeft:6}}>[{st.top},{st.bot})</span>
                  <span style={{marginLeft:6,color:st.valid?"#27ae60":"#e74c3c",fontWeight:"bold"}}>{st.valid?`${st.bot-st.top}`:"0"}</span>
                </div>
              ))}
            </div>
          )}

          <div style={{display:"flex",gap:20,flexWrap:"wrap"}}>
            <div>
              <div style={{fontSize:11,color:"#666",marginBottom:2,fontWeight:600}}>BWT matrix interval</div>
              <div style={{fontFamily:"monospace",fontSize:12}}>
                {fCol.split("").map((fc,i)=>{
                  const lc=bwtStr[i];
                  const inInterval=curStep&&i>=curStep.top&&i<curStep.bot;
                  const prevInterval=curStep&&i>=curStep.prevTop&&i<curStep.prevBot;
                  return (
                    <div key={i} style={{
                      display:"flex",alignItems:"center",gap:4,
                      background:inInterval?"#fff3cd":prevInterval?"#f0f0f0":"transparent",
                      borderLeft:inInterval?"3px solid #f39c12":prevInterval?"3px solid #ddd":"3px solid transparent",
                      paddingLeft:4,marginBottom:1,borderRadius:"0 3px 3px 0",
                    }}>
                      <span style={{color:"#bbb",fontSize:10,minWidth:20}}>{i}</span>
                      <Ch c={fc} bold={inInterval}/>
                      <span style={{color:"#ddd",fontSize:10,margin:"0 4px"}}>...</span>
                      <Ch c={lc} bold={inInterval}/>
                    </div>
                  );
                })}
              </div>
            </div>

            {done&&(
              <div style={{flex:1,minWidth:160}}>
                <div style={{fontSize:11,color:"#666",marginBottom:4,fontWeight:600}}>Result</div>
                <div style={{padding:"12px 14px",borderRadius:6,border:`2px solid ${matchCount>0?"#2ecc71":"#e74c3c"}`,background:matchCount>0?"#f0fff4":"#fff5f5"}}>
                  {matchCount>0?(
                    <>
                      <div style={{color:"#27ae60",fontWeight:"bold",fontSize:14,marginBottom:4}}>{matchCount} match{matchCount>1?"es":""} found</div>
                      <div style={{fontSize:12,color:"#555"}}>
                        {"Position" + (matchCount>1?"s":"") + ": "}
                        {matchPositions.map((p,i)=>(
                          <span key={i} style={{fontFamily:"monospace",background:"#fff3cd",padding:"1px 4px",borderRadius:3,marginRight:4}}>{p}</span>
                        ))}
                      </div>
                    </>
                  ):(
                    <div style={{color:"#e74c3c",fontWeight:"bold",fontSize:14}}>Pattern not found</div>
                  )}
                </div>
              </div>
            )}
          </div>
        </>
      )}
    </div>
  );
}

// ── Main App ─────────────────────────────────────────────────────────────────
export default function App(){
  const [tab,setTab]=useState("build");
  const tabs=[["build","Build BWT"],["reconstruct","Reconstruct"],["search","Pattern Search"]];
  return (
    <div style={{fontFamily:"system-ui,sans-serif",maxWidth:900,margin:"0 auto",padding:24,color:"#222"}}>
      <h2 style={{margin:"0 0 4px",fontWeight:700,letterSpacing:-0.5}}>Burrows-Wheeler Transform</h2>
      <p style={{color:"#666",margin:"0 0 16px",fontSize:13}}>
        Explore BWT construction, genome reconstruction via LF-mapping, and efficient pattern search.
      </p>
      <div style={{display:"flex",gap:0,marginBottom:20,borderBottom:"2px solid #eee"}}>
        {tabs.map(([key,label])=>(
          <button key={key} onClick={()=>setTab(key)} style={{
            padding:"8px 18px",fontSize:13,border:"none",cursor:"pointer",fontWeight:600,
            background:"transparent",
            color:tab===key?"#222":"#aaa",
            borderBottom:tab===key?"3px solid #222":"3px solid transparent",
            marginBottom:-2,
          }}>{label}</button>
        ))}
      </div>
      {tab==="build"&&<BuildTab/>}
      {tab==="reconstruct"&&<ReconstructTab/>}
      {tab==="search"&&<SearchTab/>}
    </div>
  );
}
