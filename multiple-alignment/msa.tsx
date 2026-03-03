import { useState, useEffect, useRef } from "react";

const MAX_SEQS = 8;
const MAX_LEN = 40;
const BASES = ["A","C","G","T","-"];
const BASE_COLORS = { A:"#2ecc71", C:"#3498db", G:"#f39c12", T:"#e74c3c", "-":"#bbb" };
const LEAF_COLORS = ["#e74c3c","#3498db","#2ecc71","#f39c12","#9b59b6","#1abc9c","#e67e22","#34495e"];

const DEFAULT_SEQS = [
  { name:"A", seq:"ACGTACGTTG" },
  { name:"B", seq:"ACGTACGTAT" },
  { name:"C", seq:"ACGTTCGTTG" },
  { name:"D", seq:"TGCATGCACC" },
  { name:"E", seq:"TGCATGCATC" },
  { name:"F", seq:"GGTTTTCCAA" },
  { name:"G", seq:"GGTTTACCAA" },
];

function sanitize(s){ return s.toUpperCase().replace(/[^ACGT]/g,"").slice(0,MAX_LEN); }

// ── Edit distance ────────────────────────────────────────────────────────────
function editDist(a,b){
  const m=a.length,n=b.length;
  const dp=Array.from({length:m+1},(_,i)=>Array.from({length:n+1},(_,j)=>i===0?j:j===0?i:0));
  for(let i=1;i<=m;i++) for(let j=1;j<=n;j++)
    dp[i][j]=a[i-1]===b[j-1]?dp[i-1][j-1]:1+Math.min(dp[i-1][j-1],dp[i-1][j],dp[i][j-1]);
  return dp[m][n];
}

// ── UPGMA ────────────────────────────────────────────────────────────────────
function upgma(seqs){
  let clusters=seqs.map((s,i)=>({ id:i, name:s.name, height:0, leaf:true, seqIdx:i }));
  let dist=seqs.map((_,i)=>seqs.map((_,j)=>i===j?0:editDist(seqs[i].seq,seqs[j].seq)));
  let nextId=seqs.length;
  while(clusters.length>1){
    const k=clusters.length;
    let mi=0,mj=1,md=Infinity;
    for(let i=0;i<k;i++) for(let j=i+1;j<k;j++) if(dist[i][j]<md){md=dist[i][j];mi=i;mj=j;}
    const ci=clusters[mi],cj=clusters[mj];
    const h=md/2;
    const node={ id:nextId++, name:`(${ci.name},${cj.name})`, height:h, leaf:false,
      left:ci, right:cj, size:(ci.size||1)+(cj.size||1),
      branchLeft:h-ci.height, branchRight:h-cj.height };
    const rem=clusters.filter((_,i)=>i!==mi&&i!==mj);
    const newDist=[];
    for(let i=0;i<rem.length;i++){
      const row=[];
      for(let j=0;j<rem.length;j++) row.push(dist[clusters.indexOf(rem[i])][clusters.indexOf(rem[j])]);
      const si=(ci.size||1),sj=(cj.size||1);
      row.push((dist[mi][clusters.indexOf(rem[i])]*si+dist[mj][clusters.indexOf(rem[i])]*sj)/(si+sj));
      newDist.push(row);
    }
    const lastRow=rem.map(r=>{
      const si=(ci.size||1),sj=(cj.size||1);
      return (dist[mi][clusters.indexOf(r)]*si+dist[mj][clusters.indexOf(r)]*sj)/(si+sj);
    });
    lastRow.push(0); newDist.push(lastRow);
    clusters=[...rem,node]; dist=newDist;
  }
  return clusters[0];
}

// ── Profile: array of columns, each col = {A,C,G,T,"-": freq} ───────────────
function seqToProfile(seq){
  return seq.split("").map(b=>{ const c={A:0,C:0,G:0,T:0,"-":0}; c[b]=1; return c; });
}

function profileScore(colA, colB, gapOpen=-2, match=1, mismatch=-1){
  let score=0;
  for(const b of ["A","C","G","T"]){
    for(const c of ["A","C","G","T"]){
      score += colA[b]*colB[c]*(b===c?match:mismatch);
    }
    score += colA[b]*colB["-"]*gapOpen;
    score += colA["-"]*colB[b]*gapOpen;
  }
  score += colA["-"]*colB["-"]*0;
  return score;
}

function alignProfiles(profA, profB, gapOpen=-2, match=1, mismatch=-1){
  const m=profA.length, n=profB.length;
  const dp=Array.from({length:m+1},()=>Array(n+1).fill(0));
  const tb=Array.from({length:m+1},()=>Array(n+1).fill(""));
  for(let i=1;i<=m;i++){ dp[i][0]=dp[i-1][0]+gapOpen; tb[i][0]="up"; }
  for(let j=1;j<=n;j++){ dp[0][j]=dp[0][j-1]+gapOpen; tb[0][j]="left"; }
  for(let i=1;i<=m;i++) for(let j=1;j<=n;j++){
    const diag=dp[i-1][j-1]+profileScore(profA[i-1],profB[j-1],gapOpen,match,mismatch);
    const up=dp[i-1][j]+gapOpen;
    const left=dp[i][j-1]+gapOpen;
    const best=Math.max(diag,up,left);
    dp[i][j]=best;
    tb[i][j]=best===diag?"diag":best===up?"up":"left";
  }
  // traceback
  const alignedA=[], alignedB=[];
  let i=m,j=n;
  while(i>0||j>0){
    if(i>0&&j>0&&tb[i][j]==="diag"){ alignedA.unshift(profA[i-1]); alignedB.unshift(profB[j-1]); i--;j--; }
    else if(i>0&&(j===0||tb[i][j]==="up")){
      alignedA.unshift(profA[i-1]);
      alignedB.unshift({A:0,C:0,G:0,T:0,"-":1});
      i--;
    } else {
      alignedA.unshift({A:0,C:0,G:0,T:0,"-":1});
      alignedB.unshift(profB[j-1]);
      j--;
    }
  }
  return { alignedA, alignedB, score:dp[m][n] };
}

function mergeProfiles(alignedA, alignedB, wA, wB){
  return alignedA.map((colA,i)=>{
    const colB=alignedB[i];
    const merged={A:0,C:0,G:0,T:0,"-":0};
    for(const b of ["A","C","G","T","-"]){
      merged[b]=(colA[b]*wA+colB[b]*wB)/(wA+wB);
    }
    return merged;
  });
}

// ── Build progressive alignment steps ────────────────────────────────────────
function buildMSASteps(seqs, tree){
  const steps=[];
  // map nodeId -> { profile, sequences (array of aligned strings), weight }
  const nodeData={};

  // init leaves
  function initLeaves(node){
    if(node.leaf){
      const seq=seqs[node.seqIdx].seq;
      nodeData[node.id]={ profile:seqToProfile(seq), sequences:[seq], weight:1, name:node.name };
    } else {
      initLeaves(node.left); initLeaves(node.right);
    }
  }
  initLeaves(tree);

  function processNode(node){
    if(node.leaf) return;
    processNode(node.left); processNode(node.right);
    const dA=nodeData[node.left.id], dB=nodeData[node.right.id];
    const { alignedA, alignedB, score }=alignProfiles(dA.profile, dB.profile);
    const merged=mergeProfiles(alignedA, alignedB, dA.weight, dB.weight);

    // extend sequences with gaps
    const extA=dA.sequences.map(s=>{
      let si=0; return alignedA.map(col=>col["-"]===1?"−":s[si++]||"-").join("");
    });
    const extB=dB.sequences.map(s=>{
      let si=0; return alignedB.map(col=>col["-"]===1?"−":s[si++]||"-").join("");
    });
    // clean up sentinel
    const cleanA=extA.map(s=>s.replace(/−/g,"-"));
    const cleanB=extB.map(s=>s.replace(/−/g,"-"));

    const allSeqs=[...cleanA,...cleanB];
    const weight=dA.weight+dB.weight;
    nodeData[node.id]={ profile:merged, sequences:allSeqs, weight, name:node.name };

    steps.push({
      nodeId:node.id,
      leftName:dA.name, rightName:dB.name,
      leftSeqs:dA.sequences, rightSeqs:dB.sequences,
      alignedA, alignedB,
      mergedProfile:merged,
      mergedSeqs:allSeqs,
      score,
      leftLeafNames: getLeafNames(node.left),
      rightLeafNames: getLeafNames(node.right),
      description:`Align profile "${dA.name}" (${dA.sequences.length} seq) + "${dB.name}" (${dB.sequences.length} seq) — score ${score.toFixed(1)}`,
    });
  }
  processNode(tree);
  return { steps, finalSeqs: nodeData[tree.id]?.sequences||[], finalProfile: nodeData[tree.id]?.profile||[] };
}

function getLeafNames(node){
  if(node.leaf) return [node.name];
  return [...getLeafNames(node.left),...getLeafNames(node.right)];
}

// ── Canvas: draw guide tree ──────────────────────────────────────────────────
function drawGuideTree(canvas, tree, seqNames, activeNodeId, nodeProfiles){
  const ctx=canvas.getContext("2d");
  const W=canvas.width, H=canvas.height;
  ctx.clearRect(0,0,W,H);

  const leaves=[];
  function collectLeaves(n){ if(!n) return; if(n.leaf){leaves.push(n);return;} collectLeaves(n.left); collectLeaves(n.right); }
  collectLeaves(tree);

  const pad={top:16,bottom:32,left:28,right:16};
  const drawW=W-pad.left-pad.right, drawH=H-pad.top-pad.bottom;
  const n=leaves.length;

  function maxH(node){ if(!node||node.leaf) return 0; return Math.max(node.height||0,maxH(node.left),maxH(node.right)); }
  const maxHeight=maxH(tree)||1;
  const yPos={}; leaves.forEach((l,i)=>{ yPos[l.id]=pad.top+(i+0.5)*(drawH/n); });
  function xH(h){ return pad.left+(h/maxHeight)*drawW; }

  function drawNode(node){
    if(!node) return null;
    if(node.leaf){
      const x=pad.left, y=yPos[node.id];
      const ci=seqNames.indexOf(node.name);
      ctx.fillStyle=LEAF_COLORS[ci%LEAF_COLORS.length];
      ctx.font="bold 11px monospace"; ctx.textAlign="right";
      ctx.fillText(node.name, x-3, y+4);
      return {x,y};
    }
    const lp=drawNode(node.left), rp=drawNode(node.right);
    if(!lp||!rp) return null;
    const x=xH(node.height||0), yMid=(lp.y+rp.y)/2;
    const isActive=node.id===activeNodeId;
    ctx.strokeStyle=isActive?"#e74c3c":"#888";
    ctx.lineWidth=isActive?2.5:1.5;
    ctx.beginPath(); ctx.moveTo(lp.x,lp.y); ctx.lineTo(x,lp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(rp.x,rp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(x,lp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    // dot at internal node
    ctx.beginPath(); ctx.arc(x,yMid,isActive?4:3,0,Math.PI*2);
    ctx.fillStyle=isActive?"#e74c3c":"#aaa"; ctx.fill();
    return {x,y:yMid};
  }
  drawNode(tree);

  // axis
  ctx.fillStyle="#ccc"; ctx.font="8px sans-serif"; ctx.textAlign="center";
  for(let i=0;i<=4;i++){
    const x=pad.left+(i/4)*drawW;
    ctx.fillText((i/4*maxHeight).toFixed(1),x,H-18);
    ctx.strokeStyle="#f0f0f0"; ctx.lineWidth=1;
    ctx.beginPath(); ctx.moveTo(x,pad.top); ctx.lineTo(x,H-pad.bottom); ctx.stroke();
  }
  ctx.fillStyle="#bbb"; ctx.font="9px sans-serif"; ctx.textAlign="center";
  ctx.fillText("distance",W/2,H-4);
}

// ── Profile heatmap ──────────────────────────────────────────────────────────
function ProfileHeatmap({ profile, labels, title, highlight }){
  if(!profile||profile.length===0) return null;
  const bases=["A","C","G","T","-"];
  const colW=Math.max(14, Math.min(28, Math.floor(320/profile.length)));
  return (
    <div style={{marginBottom:8}}>
      {title&&<div style={{fontSize:11,color:"#666",marginBottom:3,fontWeight:600}}>{title}</div>}
      <div style={{display:"flex",gap:1,alignItems:"flex-end"}}>
        {profile.map((col,j)=>{
          const dom=bases.reduce((a,b)=>col[b]>col[a]?b:a,"A");
          return (
            <div key={j} style={{width:colW,textAlign:"center"}}>
              {bases.filter(b=>b!=="-").map(b=>(
                col[b]>0 ? <div key={b} style={{
                  height:Math.round(col[b]*24),
                  background:BASE_COLORS[b],
                  opacity:0.2+col[b]*0.8,
                  width:"100%",
                  borderRadius:b==="A"?"2px 2px 0 0":"0",
                }}/> : <div key={b}/>
              ))}
              <div style={{
                fontSize:Math.min(colW-2,10),fontFamily:"monospace",fontWeight:"bold",
                color:BASE_COLORS[dom],marginTop:1,
                background:highlight&&j===highlight?"#fff3cd":"transparent",
              }}>{dom}</div>
            </div>
          );
        })}
      </div>
      {labels&&(
        <div style={{display:"flex",gap:1,marginTop:1}}>
          {profile.map((_,j)=>(
            <div key={j} style={{width:colW,textAlign:"center",fontSize:8,color:"#ccc"}}>{j+1}</div>
          ))}
        </div>
      )}
    </div>
  );
}

// ── Aligned sequences display ────────────────────────────────────────────────
function AlignedSeqs({ seqsA, seqsB, namesA, namesB, title }){
  const allA=seqsA||[], allB=seqsB||[];
  const maxName=Math.max(...[...namesA,...namesB].map(n=>n.length),1);
  return (
    <div style={{marginBottom:8}}>
      {title&&<div style={{fontSize:11,color:"#666",marginBottom:3,fontWeight:600}}>{title}</div>}
      <div style={{fontFamily:"monospace",fontSize:12,lineHeight:1.7}}>
        {allA.map((seq,i)=>(
          <div key={i} style={{display:"flex"}}>
            <span style={{color:LEAF_COLORS[namesA[i]?DEFAULT_SEQS.findIndex(s=>s.name===namesA[i])%8:i],
              minWidth:maxName*8+8,fontWeight:"bold",fontSize:11}}>{namesA[i]}</span>
            {seq.split("").map((b,j)=>(
              <span key={j} style={{color:BASE_COLORS[b]||"#bbb",fontWeight:"bold"}}>{b}</span>
            ))}
          </div>
        ))}
        <div style={{borderTop:"1px dashed #eee",margin:"3px 0"}}/>
        {allB.map((seq,i)=>(
          <div key={i} style={{display:"flex"}}>
            <span style={{color:LEAF_COLORS[namesB[i]?DEFAULT_SEQS.findIndex(s=>s.name===namesB[i])%8:i+4],
              minWidth:maxName*8+8,fontWeight:"bold",fontSize:11}}>{namesB[i]}</span>
            {seq.split("").map((b,j)=>(
              <span key={j} style={{color:BASE_COLORS[b]||"#bbb",fontWeight:"bold"}}>{b}</span>
            ))}
          </div>
        ))}
      </div>
    </div>
  );
}

// ── Final MSA display ────────────────────────────────────────────────────────
function FinalMSA({ seqNames, sequences }){
  if(!sequences||sequences.length===0) return null;
  const len=sequences[0]?.length||0;
  // consensus
  const consensus=Array.from({length:len},(_,j)=>{
    const counts={A:0,C:0,G:0,T:0,"-":0};
    sequences.forEach(s=>{ if(s[j]) counts[s[j]]=(counts[s[j]]||0)+1; });
    return Object.entries(counts).reduce((a,b)=>b[1]>a[1]?b:a)[0];
  }).join("");

  return (
    <div style={{fontFamily:"monospace",fontSize:12,lineHeight:1.8}}>
      {seqNames.map((name,i)=>(
        <div key={i} style={{display:"flex"}}>
          <span style={{color:LEAF_COLORS[i%LEAF_COLORS.length],minWidth:32,fontWeight:"bold",fontSize:11}}>{name}</span>
          {(sequences[i]||"").split("").map((b,j)=>(
            <span key={j} style={{color:BASE_COLORS[b]||"#bbb",fontWeight:"bold"}}>{b}</span>
          ))}
        </div>
      ))}
      <div style={{borderTop:"1px solid #eee",margin:"4px 0"}}/>
      <div style={{display:"flex"}}>
        <span style={{color:"#999",minWidth:32,fontSize:11}}>cons</span>
        {consensus.split("").map((b,j)=>(
          <span key={j} style={{color:BASE_COLORS[b]||"#bbb"}}>{b}</span>
        ))}
      </div>
    </div>
  );
}

// ── Algorithm panel ──────────────────────────────────────────────────────────
function AlgorithmPanel(){
  const [open,setOpen]=useState(false);
  return (
    <div style={{border:"1px solid #e8e8e8",borderRadius:6,overflow:"hidden",marginBottom:12}}>
      <button onClick={()=>setOpen(o=>!o)} style={{
        width:"100%",textAlign:"left",padding:"8px 12px",background:"#fafafa",
        border:"none",cursor:"pointer",display:"flex",justifyContent:"space-between",
        alignItems:"center",fontSize:13,color:"#444",fontWeight:600,
      }}>
        <span>Progressive Multiple Sequence Alignment — algorithm</span>
        <span style={{fontSize:11,color:"#aaa"}}>{open?"▲ hide":"▼ show"}</span>
      </button>
      {open&&(
        <div style={{padding:"12px 16px",background:"#fff",fontSize:12,lineHeight:1.8}}>
          <p style={{margin:"0 0 8px",color:"#555"}}>
            <strong>Progressive alignment</strong> builds a multiple sequence alignment by
            following a guide tree (built with UPGMA) and merging profiles from leaves to root.
          </p>
          <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
            <div style={{marginBottom:4}}>1. Build guide tree via UPGMA from pairwise edit distances</div>
            <div style={{marginBottom:4}}>2. Each leaf = single-sequence profile (frequency matrix)</div>
            <div style={{marginBottom:4}}>3. At each internal node (leaf → root order):</div>
            <div style={{paddingLeft:16,marginBottom:2}}>a. Align the two child profiles using Needleman-Wunsch</div>
            <div style={{paddingLeft:16,marginBottom:2}}>b. Score columns using sum-of-pairs:</div>
            <div style={{paddingLeft:32,marginBottom:2}}>S(col_i, col_j) = Σ P(a|i)·P(b|j)·score(a,b)</div>
            <div style={{paddingLeft:16,marginBottom:4}}>c. Merge aligned profiles by weighted averaging</div>
            <div>4. Final profile at root gives the multiple alignment</div>
          </div>
          <p style={{margin:0,color:"#555"}}>
            Profile columns show nucleotide frequencies. The dominant base is shown below each column.
            Gaps introduced at any step are propagated through all sequences in that profile.
          </p>
        </div>
      )}
    </div>
  );
}

// ── Main App ─────────────────────────────────────────────────────────────────
export default function App(){
  const [seqInputs,setSeqInputs]=useState(DEFAULT_SEQS);
  const [phase,setPhase]=useState("idle"); // idle | ready
  const [tree,setTree]=useState(null);
  const [steps,setSteps]=useState([]);
  const [finalSeqs,setFinalSeqs]=useState([]);
  const [currentStep,setCurrentStep]=useState(-1);
  const [playing,setPlaying]=useState(false);
  const [error,setError]=useState(null);
  const canvasRef=useRef();
  const playRef=useRef(false);

  const validSeqs=seqInputs.filter(s=>s.name.trim()&&s.seq.length>0);

  function handleBuild(){
    try {
      if(validSeqs.length<3){setError("Need at least 3 sequences.");return;}
      const t=upgma(validSeqs);
      const {steps:s,finalSeqs:fs}=buildMSASteps(validSeqs,t);
      setTree(t); setSteps(s); setFinalSeqs(fs);
      setPhase("ready"); setCurrentStep(-1);
      setPlaying(false); setError(null);
      playRef.current=false;
    } catch(e){setError("Error: "+e.message); console.error(e);}
  }

  function doStep(){ setCurrentStep(c=>Math.min(c+1,steps.length-1)); }

  async function autoPlay(){
    if(!steps.length) return;
    playRef.current=true; setPlaying(true);
    const start=currentStep+1;
    for(let i=start;i<steps.length;i++){
      if(!playRef.current) break;
      setCurrentStep(i);
      await new Promise(r=>setTimeout(r,950));
    }
    playRef.current=false; setPlaying(false);
  }
  function stopPlay(){playRef.current=false;setPlaying(false);}
  function reset(){setCurrentStep(-1);stopPlay();}

  // draw tree
  useEffect(()=>{
    if(!canvasRef.current||!tree) return;
    const activeId=currentStep>=0?steps[currentStep]?.nodeId:null;
    drawGuideTree(canvasRef.current, tree, validSeqs.map(s=>s.name), activeId, {});
  },[currentStep,tree]);

  function updateSeq(i,field,val){
    setSeqInputs(seqInputs.map((s,j)=>j===i?{...s,[field]:field==="seq"?sanitize(val):val}:s));
    setPhase("idle"); setTree(null); setSteps([]); setCurrentStep(-1);
  }
  function addSeq(){
    if(seqInputs.length>=MAX_SEQS) return;
    setSeqInputs([...seqInputs,{name:String.fromCharCode(65+seqInputs.length),seq:""}]);
    setPhase("idle");
  }
  function removeSeq(i){
    if(seqInputs.length<=3) return;
    setSeqInputs(seqInputs.filter((_,j)=>j!==i));
    setPhase("idle");
  }

  const curStep=currentStep>=0?steps[currentStep]:null;
  const done=currentStep===steps.length-1&&steps.length>0;
  const canvasH=Math.max(180,validSeqs.length*34);

  return (
    <div style={{fontFamily:"system-ui,sans-serif",maxWidth:1020,margin:"0 auto",padding:24,color:"#222"}}>
      <h2 style={{margin:"0 0 4px",fontWeight:700,letterSpacing:-0.5}}>Multiple Sequence Alignment</h2>
      <p style={{color:"#666",margin:"0 0 16px",fontSize:13}}>
        Progressive alignment following a UPGMA guide tree. Step through profile merges to build the MSA.
      </p>

      {/* Controls */}
      <div style={{display:"flex",gap:16,flexWrap:"wrap",marginBottom:16,alignItems:"flex-start"}}>
        <div style={{flex:"1 1 280px"}}>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:6}}>
            Sequences (3–{MAX_SEQS}, ACGT, max {MAX_LEN} bases)
          </label>
          {seqInputs.map((s,i)=>(
            <div key={i} style={{display:"flex",gap:4,marginBottom:4,alignItems:"center"}}>
              <input value={s.name} onChange={e=>updateSeq(i,"name",e.target.value)}
                style={{width:36,fontFamily:"monospace",fontSize:12,padding:"3px 4px",border:"1px solid #ddd",borderRadius:4,textAlign:"center"}}/>
              <input value={s.seq} onChange={e=>updateSeq(i,"seq",e.target.value)} placeholder="ACGT…"
                style={{flex:1,fontFamily:"monospace",fontSize:12,padding:"3px 5px",
                  border:`1px solid ${LEAF_COLORS[i%LEAF_COLORS.length]}55`,borderRadius:4,letterSpacing:1}}/>
              <span style={{fontSize:10,color:"#bbb",minWidth:28}}>{s.seq.length}bp</span>
              <button onClick={()=>removeSeq(i)} disabled={seqInputs.length<=3}
                style={{border:"none",background:"none",cursor:seqInputs.length>3?"pointer":"default",
                  color:seqInputs.length>3?"#bbb":"#e8e8e8",fontSize:15,padding:"0 2px"}}>×</button>
            </div>
          ))}
          <button onClick={addSeq} disabled={seqInputs.length>=MAX_SEQS}
            style={{fontSize:11,padding:"2px 8px",border:"1px solid #ddd",borderRadius:3,
              background:seqInputs.length>=MAX_SEQS?"#f4f4f4":"#fff",
              color:seqInputs.length>=MAX_SEQS?"#ccc":"#444",
              cursor:seqInputs.length>=MAX_SEQS?"not-allowed":"pointer",marginTop:2}}>
            + Add sequence
          </button>
        </div>

        <div style={{display:"flex",flexDirection:"column",gap:10,minWidth:180}}>
          {phase==="idle"
            ?<button onClick={handleBuild} style={{padding:"9px 16px",background:"#222",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
              Build guide tree &amp; align
            </button>
            :<button onClick={()=>{setPhase("idle");setTree(null);setSteps([]);setCurrentStep(-1);stopPlay();}}
              style={{padding:"9px 16px",background:"#555",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13}}>
              ↺ Start over
            </button>
          }
          {error&&<div style={{fontSize:11,color:"#e74c3c"}}>{error}</div>}

          {phase==="ready"&&steps.length>0&&(<>
            <div style={{display:"flex",gap:6}}>
              <button onClick={reset} style={{padding:"5px 10px",fontSize:12,border:"1px solid #ddd",borderRadius:4,background:"#fff",cursor:"pointer"}}>↺ Reset</button>
              <button onClick={doStep} disabled={playing||done}
                style={{padding:"5px 10px",fontSize:12,border:"1px solid #3498db",borderRadius:4,
                  background:playing||done?"#a0c4e8":"#3498db",color:"#fff",
                  cursor:playing||done?"default":"pointer",fontWeight:600}}>
                Step →
              </button>
            </div>
            {!playing
              ?<button onClick={autoPlay} disabled={done}
                  style={{padding:"6px 16px",background:done?"#a8e6c2":"#2ecc71",color:"#fff",
                    border:"none",borderRadius:4,cursor:done?"default":"pointer",fontSize:12}}>▶ Auto-play</button>
              :<button onClick={stopPlay}
                  style={{padding:"6px 16px",background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontSize:12}}>■ Stop</button>
            }
            <div style={{fontSize:11,color:"#888"}}>Step {Math.max(0,currentStep+1)} / {steps.length}</div>
          </>)}
        </div>
      </div>

      <AlgorithmPanel/>

      {/* Step description */}
      {curStep&&(
        <div style={{marginBottom:12,padding:"8px 12px",background:"#fff8e1",border:"1px solid #f39c12",borderRadius:6,fontSize:13,color:"#555"}}>
          <strong>Step {currentStep+1}:</strong> {curStep.description}
        </div>
      )}
      {phase==="ready"&&currentStep<0&&(
        <div style={{marginBottom:12,padding:"8px 12px",background:"#f0f8ff",border:"1px solid #3498db",borderRadius:6,fontSize:13,color:"#555"}}>
          Guide tree built. Press <strong>Step →</strong> or <strong>▶ Auto-play</strong> to begin progressive alignment.
        </div>
      )}

      {/* Main layout */}
      {phase==="ready"&&(
        <div style={{display:"flex",gap:20,flexWrap:"wrap",alignItems:"flex-start"}}>
          {/* Left: guide tree */}
          <div style={{flex:"0 0 auto"}}>
            <h4 style={{margin:"0 0 6px",fontSize:13,color:"#444"}}>Guide tree (UPGMA)</h4>
            <canvas ref={canvasRef} width={220} height={canvasH}
              style={{border:"1px solid #eee",borderRadius:6,display:"block",background:"#fff"}}/>
            <div style={{fontSize:10,color:"#bbb",marginTop:3}}>Red = active merge node</div>
          </div>

          {/* Right: step detail */}
          <div style={{flex:"1 1 360px"}}>
            {curStep&&!done&&(<>
              <h4 style={{margin:"0 0 8px",fontSize:13,color:"#444"}}>Profile alignment at this step</h4>

              {/* Left and right profiles before alignment */}
              <div style={{display:"flex",gap:16,flexWrap:"wrap",marginBottom:10}}>
                <div style={{flex:"1 1 140px"}}>
                  <ProfileHeatmap profile={curStep.alignedA} title={`Profile "${curStep.leftName}" (aligned)`} labels/>
                </div>
                <div style={{flex:"1 1 140px"}}>
                  <ProfileHeatmap profile={curStep.alignedB} title={`Profile "${curStep.rightName}" (aligned)`} labels/>
                </div>
              </div>

              {/* Merged profile */}
              <ProfileHeatmap profile={curStep.mergedProfile} title="Merged profile" labels/>

              {/* Sequences being aligned */}
              <h4 style={{margin:"10px 0 6px",fontSize:13,color:"#444"}}>Sequences after alignment</h4>
              <AlignedSeqs
                seqsA={curStep.leftSeqs} seqsB={curStep.rightSeqs}
                namesA={curStep.leftLeafNames} namesB={curStep.rightLeafNames}
              />
            </>)}

            {done&&(
              <>
                <h4 style={{margin:"0 0 8px",fontSize:13,color:"#27ae60"}}>✓ Final multiple sequence alignment</h4>
                <FinalMSA seqNames={validSeqs.map(s=>s.name)} sequences={finalSeqs}/>
                <div style={{marginTop:10,fontSize:11,color:"#888"}}>
                  Alignment length: {finalSeqs[0]?.length||0} columns · {validSeqs.length} sequences
                </div>
              </>
            )}

            {!curStep&&!done&&(
              <div style={{color:"#bbb",fontSize:13,fontStyle:"italic",paddingTop:20}}>
                Step through the alignment to see profiles and merged sequences here.
              </div>
            )}
          </div>
        </div>
      )}
    </div>
  );
}
