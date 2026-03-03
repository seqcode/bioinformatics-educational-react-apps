import { useState, useEffect, useRef } from "react";

const MAX_SEQS = 8;
const MAX_SEQ_LEN = 40;
const LEAF_COLORS = ["#e74c3c","#3498db","#2ecc71","#f39c12","#9b59b6","#1abc9c","#e67e22","#34495e"];

const DEFAULT_SEQS = [
  { name: "A", seq: "ACGTACGTTTGA" },
  { name: "B", seq: "ACGTACGTATGA" },
  { name: "C", seq: "ACGTACGGTTGA" },
  { name: "D", seq: "TGCATGCACCGT" },
  { name: "E", seq: "TGCATGCATCGT" },
  { name: "F", seq: "GGGGTTTTCCAA" },
  { name: "G", seq: "GGGGTTTACCAA" },
];

function sanitize(s) {
  return s.toUpperCase().replace(/[^ACGT]/g, "").slice(0, MAX_SEQ_LEN);
}

function editDistance(a, b) {
  const m = a.length, n = b.length;
  const dp = Array.from({ length: m+1 }, (_, i) =>
    Array.from({ length: n+1 }, (_, j) => i === 0 ? j : j === 0 ? i : 0)
  );
  for (let i=1; i<=m; i++)
    for (let j=1; j<=n; j++)
      dp[i][j] = a[i-1]===b[j-1] ? dp[i-1][j-1] : 1+Math.min(dp[i-1][j-1],dp[i-1][j],dp[i][j-1]);
  return dp[m][n];
}

function buildInitialDistMatrix(seqs) {
  const n = seqs.length;
  const mat = Array.from({length:n}, (_,i) =>
    Array.from({length:n}, (_,j) => i===j ? 0 : editDistance(seqs[i].seq, seqs[j].seq))
  );
  return mat;
}

// ── UPGMA ──────────────────────────────────────────────────────────────────
function runUPGMA(seqs, initDist) {
  const steps = [];
  let clusters = seqs.map((s,i) => ({ ids:[i], size:1, name:s.name, height:0 }));
  let dist = initDist.map(r=>[...r]);

  while (clusters.length > 1) {
    const k = clusters.length;
    let minD=Infinity, minI=0, minJ=1;
    for (let i=0;i<k;i++) for (let j=i+1;j<k;j++)
      if (dist[i][j]<minD) { minD=dist[i][j]; minI=i; minJ=j; }

    const ci=clusters[minI], cj=clusters[minJ];
    const newHeight = minD/2;
    const newCluster = {
      ids:[...ci.ids,...cj.ids], size:ci.size+cj.size,
      name:`(${ci.name},${cj.name})`, height:newHeight,
      leftName:ci.name, rightName:cj.name,
      leftHeight:ci.height, rightHeight:cj.height,
      mergeDistance:minD,
    };

    const remaining = clusters.map((_,i)=>i).filter(i=>i!==minI&&i!==minJ);
    const newDist = [];
    for (let i=0;i<remaining.length;i++) {
      const row=[];
      for (let j=0;j<remaining.length;j++) row.push(dist[remaining[i]][remaining[j]]);
      newDist.push(row);
    }
    const newRow = remaining.map(i=>(dist[minI][i]*ci.size+dist[minJ][i]*cj.size)/(ci.size+cj.size));
    for (let i=0;i<newDist.length;i++) newDist[i].push(newRow[i]);
    newRow.push(0); newDist.push(newRow);

    const newClusters = [...remaining.map(i=>clusters[i]), newCluster];

    steps.push({
      mergedI:minI, mergedJ:minJ,
      mergedNames:[ci.name,cj.name],
      mergeDistance:minD, newHeight,
      clustersBefore:clusters.map(c=>({...c})),
      distBefore:dist.map(r=>[...r]),
      clustersAfter:newClusters,
      distAfter:newDist,
      description:`Merge "${ci.name}" + "${cj.name}" (d=${minD.toFixed(3)}, height=${newHeight.toFixed(3)})`,
    });
    clusters=newClusters; dist=newDist;
  }
  return steps;
}

// ── Neighbor-Joining ───────────────────────────────────────────────────────
function runNJ(seqs, initDist) {
  const steps = [];
  // Each cluster tracks accumulated branch length from root for drawing
  let clusters = seqs.map((s,i) => ({ ids:[i], name:s.name, branchFromParent:0 }));
  let dist = initDist.map(r=>[...r]);

  while (clusters.length > 2) {
    const n = clusters.length;
    const r = clusters.map((_,i) => dist[i].reduce((a,b)=>a+b,0));
    let minQ=Infinity, minI=0, minJ=1;
    for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
      const q = (n-2)*dist[i][j]-r[i]-r[j];
      if (q<minQ) { minQ=q; minI=i; minJ=j; }
    }

    const ci=clusters[minI], cj=clusters[minJ];
    const dij=dist[minI][minJ];
    const branchI = dij/2+(r[minI]-r[minJ])/(2*(n-2));
    const branchJ = dij-branchI;

    const newCluster = {
      ids:[...ci.ids,...cj.ids],
      name:`(${ci.name},${cj.name})`,
      branchFromParent:0,
      leftName:ci.name, rightName:cj.name,
      branchI, branchJ,
      mergeDistance:dij,
    };

    const remaining = clusters.map((_,i)=>i).filter(i=>i!==minI&&i!==minJ);
    const newDist=[];
    for (let i=0;i<remaining.length;i++) {
      const row=[];
      for (let j=0;j<remaining.length;j++) row.push(dist[remaining[i]][remaining[j]]);
      newDist.push(row);
    }
    const newRow=remaining.map(k=>(dist[minI][k]+dist[minJ][k]-dij)/2);
    for (let i=0;i<newDist.length;i++) newDist[i].push(newRow[i]);
    newRow.push(0); newDist.push(newRow);

    const newClusters=[...remaining.map(i=>clusters[i]), newCluster];

    steps.push({
      mergedI:minI, mergedJ:minJ,
      mergedNames:[ci.name,cj.name],
      mergeDistance:dij, branchI, branchJ,
      clustersBefore:clusters.map(c=>({...c})),
      distBefore:dist.map(r2=>[...r2]),
      clustersAfter:newClusters,
      distAfter:newDist,
      description:`Join "${ci.name}" + "${cj.name}" (d=${dij.toFixed(3)}, branches ${branchI.toFixed(3)}/${branchJ.toFixed(3)})`,
    });
    clusters=newClusters; dist=newDist;
  }

  if (clusters.length===2) {
    const dij=dist[0][1];
    steps.push({
      mergedI:0, mergedJ:1,
      mergedNames:[clusters[0].name,clusters[1].name],
      mergeDistance:dij, branchI:dij/2, branchJ:dij/2,
      clustersBefore:clusters.map(c=>({...c})),
      distBefore:dist.map(r2=>[...r2]),
      clustersAfter:[], distAfter:[],
      description:`Final join: "${clusters[0].name}" + "${clusters[1].name}" (d=${dij.toFixed(3)})`,
    });
  }
  return steps;
}

// ── Tree structure builders ────────────────────────────────────────────────
function buildUPGMATree(seqs, steps) {
  let nodes = seqs.map((s,i)=>({ type:"leaf", id:i, name:s.name, height:0 }));
  let clusters = seqs.map((s,i)=>({ nodeIdx:i, name:s.name, height:0 }));
  let nextId = seqs.length;

  for (const step of steps) {
    const {mergedI,mergedJ,newHeight,mergeDistance} = step;
    const ci=clusters[mergedI], cj=clusters[mergedJ];
    const h = newHeight ?? mergeDistance/2;
    const newNode = {
      type:"internal", id:nextId++, height:h,
      left:nodes[ci.nodeIdx], right:nodes[cj.nodeIdx],
      branchLeft: h-(ci.height||0),
      branchRight: h-(cj.height||0),
    };
    nodes.push(newNode);
    const remaining=clusters.filter((_,i)=>i!==mergedI&&i!==mergedJ);
    remaining.push({ nodeIdx:nodes.length-1, name:step.clustersAfter.slice(-1)[0]?.name||"root", height:h });
    clusters=remaining;
  }
  return nodes[nodes.length-1];
}

function buildNJTree(seqs, steps) {
  // Build an unrooted tree stored as adjacency; then lay out for drawing
  // We track nodes with explicit branch lengths
  let nodes = seqs.map((s,i)=>({ type:"leaf", id:i, name:s.name }));
  let clusters = seqs.map((s,i)=>({ nodeIdx:i, name:s.name }));
  let nextId = seqs.length;

  for (const step of steps) {
    const {mergedI,mergedJ,branchI,branchJ} = step;
    const ci=clusters[mergedI], cj=clusters[mergedJ];
    const newNode = {
      type:"internal", id:nextId++,
      left:nodes[ci.nodeIdx], right:nodes[cj.nodeIdx],
      branchLeft: branchI ?? step.mergeDistance/2,
      branchRight: branchJ ?? step.mergeDistance/2,
    };
    nodes.push(newNode);
    const remaining=clusters.filter((_,i)=>i!==mergedI&&i!==mergedJ);
    remaining.push({ nodeIdx:nodes.length-1, name:step.clustersAfter.slice(-1)[0]?.name||"root" });
    clusters=remaining;
  }
  return nodes[nodes.length-1];
}

// ── Canvas drawing ─────────────────────────────────────────────────────────
function drawUPGMA(canvas, tree, seqNames, visibleMerges) {
  const ctx=canvas.getContext("2d");
  const W=canvas.width, H=canvas.height;
  ctx.clearRect(0,0,W,H);

  const leaves=[];
  function collectLeaves(n){ if(!n) return; if(n.type==="leaf"){leaves.push(n);return;} collectLeaves(n.left); collectLeaves(n.right); }
  collectLeaves(tree);

  const pad={top:20,bottom:40,left:55,right:10};
  const drawW=W-pad.left-pad.right, drawH=H-pad.top-pad.bottom;
  const n=leaves.length;

  function maxH(node){ if(!node||node.type==="leaf") return 0; return Math.max(node.height||0,maxH(node.left),maxH(node.right)); }
  const maxHeight=maxH(tree)||1;
  const yPos={}; leaves.forEach((l,i)=>{ yPos[l.id]=pad.top+(i+0.5)*(drawH/n); });
  function xH(h){ return pad.left+(h/maxHeight)*drawW; }

  let mergeCount=0;
  function drawNode(node){
    if(!node) return null;
    if(node.type==="leaf"){
      const x=pad.left, y=yPos[node.id];
      const ci=seqNames.indexOf(node.name);
      ctx.fillStyle=LEAF_COLORS[ci%LEAF_COLORS.length];
      ctx.font="bold 11px monospace"; ctx.textAlign="right";
      ctx.fillText(node.name, x-4, y+4);
      return {x,y};
    }
    const lp=drawNode(node.left), rp=drawNode(node.right);
    if(!lp||!rp) return null;
    mergeCount++;
    if(mergeCount>visibleMerges) return null;
    const x=xH(node.height||0), yMid=(lp.y+rp.y)/2;
    const isNewest=mergeCount===visibleMerges;
    ctx.strokeStyle=isNewest?"#e74c3c":"#555"; ctx.lineWidth=isNewest?2.5:1.5;
    ctx.beginPath(); ctx.moveTo(lp.x,lp.y); ctx.lineTo(x,lp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(rp.x,rp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(x,lp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    return {x,y:yMid};
  }
  drawNode(tree);

  // x-axis
  ctx.fillStyle="#bbb"; ctx.font="9px sans-serif"; ctx.textAlign="center";
  for(let i=0;i<=5;i++){
    const x=pad.left+(i/5)*drawW;
    ctx.fillText((i/5*maxHeight).toFixed(1), x, H-22);
    ctx.strokeStyle="#eee"; ctx.lineWidth=1;
    ctx.beginPath(); ctx.moveTo(x,pad.top); ctx.lineTo(x,H-pad.bottom); ctx.stroke();
  }
  ctx.fillStyle="#999"; ctx.font="10px sans-serif"; ctx.textAlign="center";
  ctx.fillText("distance", W/2, H-8);
}

function drawNJ(canvas, tree, seqNames, visibleMerges) {
  // Use the same UPGMA-style layout but with NJ branch lengths to position the internal nodes
  const ctx=canvas.getContext("2d");
  const W=canvas.width, H=canvas.height;
  ctx.clearRect(0,0,W,H);

  const leaves=[];
  function collectLeaves(n){ if(!n) return; if(n.type==="leaf"){leaves.push(n);return;} collectLeaves(n.left); collectLeaves(n.right); }
  collectLeaves(tree);

  const pad={top:20,bottom:40,left:55,right:10};
  const drawW=W-pad.left-pad.right, drawH=H-pad.top-pad.bottom;
  const n=leaves.length;

  // Compute x position of each internal node as the average branch distance from leaves
  function nodeX(node){
    if(!node||node.type==="leaf") return 0;
    const lx=nodeX(node.left)+(node.branchLeft||0);
    const rx=nodeX(node.right)+(node.branchRight||0);
    return (lx+rx)/2;
  }
  // Max x is the furthest any leaf sits from the root, not just the root nodeX
  function maxLeafX(node, acc=0){
    if(!node) return acc;
    if(node.type==="leaf") return acc;
    return Math.max(
      maxLeafX(node.left,  acc+(node.branchLeft||0)),
      maxLeafX(node.right, acc+(node.branchRight||0))
    );
  }
  const maxHeight=maxLeafX(tree)||1;

  const yPos={}; leaves.forEach((l,i)=>{ yPos[l.id]=pad.top+(i+0.5)*(drawH/n); });
  function xH(h){ return pad.left+(h/maxHeight)*drawW; }

  let mergeCount=0;
  function drawNode(node){
    if(!node) return null;
    if(node.type==="leaf"){
      const x=pad.left, y=yPos[node.id];
      const ci=seqNames.indexOf(node.name);
      ctx.fillStyle=LEAF_COLORS[ci%LEAF_COLORS.length];
      ctx.font="bold 11px monospace"; ctx.textAlign="right";
      ctx.fillText(node.name, x-4, y+4);
      return {x,y};
    }
    const lp=drawNode(node.left), rp=drawNode(node.right);
    if(!lp||!rp) return null;
    mergeCount++;
    if(mergeCount>visibleMerges) return null;
    const x=xH(nodeX(node)), yMid=(lp.y+rp.y)/2;
    const isNewest=mergeCount===visibleMerges;
    ctx.strokeStyle=isNewest?"#e74c3c":"#555"; ctx.lineWidth=isNewest?2.5:1.5;
    ctx.beginPath(); ctx.moveTo(lp.x,lp.y); ctx.lineTo(x,lp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(rp.x,rp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(x,lp.y); ctx.lineTo(x,rp.y); ctx.stroke();
    return {x,y:yMid};
  }
  drawNode(tree);

  // x-axis
  ctx.fillStyle="#bbb"; ctx.font="9px sans-serif"; ctx.textAlign="center";
  for(let i=0;i<=5;i++){
    const x=pad.left+(i/5)*drawW;
    ctx.fillText((i/5*maxHeight).toFixed(2), x, H-22);
    ctx.strokeStyle="#eee"; ctx.lineWidth=1;
    ctx.beginPath(); ctx.moveTo(x,pad.top); ctx.lineTo(x,H-pad.bottom); ctx.stroke();
  }
  ctx.fillStyle="#999"; ctx.font="10px sans-serif"; ctx.textAlign="center";
  ctx.fillText("branch length", W/2, H-8);
}

// ── Distance matrix component ──────────────────────────────────────────────
function DistMatrix({ labels, matrix, highlightI, highlightJ }) {
  const maxVal=Math.max(...matrix.flat().filter(v=>v>0),1);
  return (
    <div style={{overflowX:"auto"}}>
      <table style={{borderCollapse:"collapse",fontSize:11,fontFamily:"monospace"}}>
        <thead>
          <tr>
            <th style={{padding:"3px 5px"}}/>
            {labels.map((l,j)=>(
              <th key={j} style={{padding:"3px 5px",color:LEAF_COLORS[j%LEAF_COLORS.length],fontWeight:"bold",textAlign:"center"}}>{l}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {labels.map((l,i)=>(
            <tr key={i}>
              <td style={{padding:"3px 5px",color:LEAF_COLORS[i%LEAF_COLORS.length],fontWeight:"bold"}}>{l}</td>
              {matrix[i].map((v,j)=>{
                const isHL=(i===highlightI&&j===highlightJ)||(i===highlightJ&&j===highlightI);
                const intensity=v/maxVal;
                return (
                  <td key={j} style={{
                    padding:"3px 7px",textAlign:"center",
                    background:i===j?"#f8f8f8":isHL?"#fff3cd":`rgba(52,152,219,${intensity*0.35})`,
                    border:isHL?"2px solid #f39c12":"1px solid #eee",
                    fontWeight:isHL?"bold":"normal",
                    color:i===j?"#ccc":"#333",
                  }}>{i===j?"—":v.toFixed(2)}</td>
                );
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

// ── Algorithm panel ────────────────────────────────────────────────────────
function AlgorithmPanel({ mode }) {
  const [open,setOpen]=useState(false);
  return (
    <div style={{border:"1px solid #e8e8e8",borderRadius:6,overflow:"hidden",marginBottom:12}}>
      <button onClick={()=>setOpen(o=>!o)} style={{
        width:"100%",textAlign:"left",padding:"8px 12px",
        background:"#fafafa",border:"none",cursor:"pointer",
        display:"flex",justifyContent:"space-between",alignItems:"center",
        fontSize:13,color:"#444",fontWeight:600,
      }}>
        <span>{mode==="upgma"?"UPGMA":"Neighbor-Joining"} — algorithm</span>
        <span style={{fontSize:11,color:"#aaa"}}>{open?"▲ hide":"▼ show"}</span>
      </button>
      {open&&(
        <div style={{padding:"12px 16px",background:"#fff",fontSize:12,lineHeight:1.8}}>
          {mode==="upgma"?(<>
            <p style={{margin:"0 0 8px",color:"#555"}}>
              <strong>UPGMA</strong> (Unweighted Pair Group Method with Arithmetic mean) builds a
              rooted ultrametric tree. It assumes a molecular clock — all leaves are equidistant from the root.
            </p>
            <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
              <div style={{marginBottom:4}}>1. Find min d(i,j) in distance matrix</div>
              <div style={{marginBottom:4}}>2. Create node u at height h = d(i,j) / 2</div>
              <div style={{marginBottom:4}}>3. Update distances (size-weighted average):</div>
              <div style={{paddingLeft:16}}>d(u,k) = ( |i|·d(i,k) + |j|·d(j,k) ) / ( |i|+|j| )</div>
              <div style={{marginTop:4}}>4. Remove i,j; add u. Repeat until one cluster.</div>
            </div>
            <p style={{margin:0,color:"#555"}}>Branch length from child c to u: <code>h(u) − h(c)</code></p>
          </>):(<>
            <p style={{margin:"0 0 8px",color:"#555"}}>
              <strong>Neighbor-Joining</strong> builds an <em>unrooted</em> tree with variable branch lengths.
              It corrects for unequal rates by using a transformed Q-matrix to find optimal neighbors.
            </p>
            <div style={{fontFamily:"monospace",background:"#f6f8fa",borderRadius:4,padding:"8px 12px",marginBottom:8}}>
              <div style={{marginBottom:4}}>1. Compute net divergence: r(i) = Σⱼ d(i,j)</div>
              <div style={{marginBottom:4}}>2. Compute Q-matrix:</div>
              <div style={{paddingLeft:16,marginBottom:4}}>Q(i,j) = (n−2)·d(i,j) − r(i) − r(j)</div>
              <div style={{marginBottom:4}}>3. Join min Q(i,j); compute branch lengths:</div>
              <div style={{paddingLeft:16,marginBottom:2}}>b(i,u) = d(i,j)/2 + (r(i)−r(j)) / 2(n−2)</div>
              <div style={{paddingLeft:16,marginBottom:4}}>b(j,u) = d(i,j) − b(i,u)</div>
              <div style={{marginBottom:4}}>4. Update: d(u,k) = (d(i,k)+d(j,k)−d(i,j)) / 2</div>
              <div>5. Remove i,j; add u. Repeat until 2 nodes remain.</div>
            </div>
          </>)}
        </div>
      )}
    </div>
  );
}

// ── Main app ───────────────────────────────────────────────────────────────
export default function App() {
  const [seqInputs,setSeqInputs]=useState(DEFAULT_SEQS);
  const [mode,setMode]=useState("upgma");
  // phase: "idle" | "dist" | "ready"
  const [phase,setPhase]=useState("idle");
  const [initDist,setInitDist]=useState(null);
  const [steps,setSteps]=useState([]);
  const [tree,setTree]=useState(null);
  const [currentStep,setCurrentStep]=useState(-1);
  const [playing,setPlaying]=useState(false);
  const [error,setError]=useState(null);
  const canvasRef=useRef();
  const playRef=useRef(false);

  const validSeqs=seqInputs.filter(s=>s.name.trim()&&s.seq.length>0);

  function handleMakeDistMatrix() {
    try {
      if(validSeqs.length<3){setError("Need at least 3 sequences.");return;}
      const dist=buildInitialDistMatrix(validSeqs);
      setInitDist(dist);
      setPhase("dist");
      setSteps([]); setTree(null); setCurrentStep(-1); setError(null);
    } catch(e){setError("Error: "+e.message);}
  }

  function handleBuildTree() {
    try {
      const dist=initDist;
      const s=mode==="upgma"?runUPGMA(validSeqs,dist):runNJ(validSeqs,dist);
      const t=mode==="upgma"?buildUPGMATree(validSeqs,s):buildNJTree(validSeqs,s);
      setSteps(s); setTree(t); setCurrentStep(-1);
      setPhase("ready"); setPlaying(false); setError(null);
      playRef.current=false;
    } catch(e){setError("Error: "+e.message);}
  }

  function doStep() { setCurrentStep(c=>Math.min(c+1,steps.length-1)); }

  async function autoPlay() {
    if(!steps.length) return;
    playRef.current=true; setPlaying(true);
    for(let i=currentStep+1;i<steps.length;i++){
      if(!playRef.current) break;
      setCurrentStep(i);
      await new Promise(r=>setTimeout(r,900));
    }
    playRef.current=false; setPlaying(false);
  }
  function stopPlay(){playRef.current=false;setPlaying(false);}
  function reset(){setCurrentStep(-1);stopPlay();}

  useEffect(()=>{
    if(!canvasRef.current||!tree) return;
    const draw=mode==="upgma"?drawUPGMA:drawNJ;
    draw(canvasRef.current, tree, validSeqs.map(s=>s.name), Math.max(0,currentStep+1), steps.length);
  },[currentStep,tree,mode,steps.length]);

  // Matrix display
  const curStepData=currentStep>=0?steps[currentStep]:null;
  const nextStepData=steps[currentStep+1]??null;
  const displayDist=curStepData?curStepData.distAfter:initDist;
  const displayLabels=curStepData
    ?curStepData.clustersAfter.map(c=>c.name)
    :validSeqs.map(s=>s.name);
  const hlI=nextStepData?.mergedI??-1;
  const hlJ=nextStepData?.mergedJ??-1;

  // revealed merge history
  const revealedSteps=steps.slice(0,currentStep+1);

  function updateSeq(i,field,val){
    setSeqInputs(seqInputs.map((s,j)=>j===i?{...s,[field]:field==="seq"?sanitize(val):val}:s));
    setPhase("idle"); setInitDist(null); setSteps([]); setTree(null); setCurrentStep(-1);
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

  const canvasH=Math.max(220,validSeqs.length*36);

  return (
    <div style={{fontFamily:"system-ui,sans-serif",maxWidth:1000,margin:"0 auto",padding:24,color:"#222"}}>
      <h2 style={{margin:"0 0 4px",fontWeight:700,letterSpacing:-0.5}}>Phylogenetic Tree Builder</h2>
      <p style={{color:"#666",margin:"0 0 16px",fontSize:13}}>
        Build phylogenetic trees using UPGMA or Neighbor-Joining from pairwise edit distances.
        Step through the iterative merging process to see the tree grow.
      </p>

      {/* Controls */}
      <div style={{display:"flex",gap:16,flexWrap:"wrap",marginBottom:16,alignItems:"flex-start"}}>
        {/* Sequences */}
        <div style={{flex:"1 1 300px"}}>
          <label style={{fontSize:12,color:"#666",display:"block",marginBottom:6}}>
            Sequences (3–{MAX_SEQS}, ACGT only, max {MAX_SEQ_LEN} bases)
          </label>
          {seqInputs.map((s,i)=>(
            <div key={i} style={{display:"flex",gap:4,marginBottom:4,alignItems:"center"}}>
              <input value={s.name} onChange={e=>updateSeq(i,"name",e.target.value)}
                style={{width:40,fontFamily:"monospace",fontSize:12,padding:"3px 5px",border:"1px solid #ddd",borderRadius:4,textAlign:"center"}}/>
              <input value={s.seq} onChange={e=>updateSeq(i,"seq",e.target.value)} placeholder="ACGT…"
                style={{flex:1,fontFamily:"monospace",fontSize:12,padding:"3px 5px",
                  border:`1px solid ${LEAF_COLORS[i%LEAF_COLORS.length]}55`,borderRadius:4,letterSpacing:1}}/>
              <span style={{fontSize:10,color:"#bbb",minWidth:28}}>{s.seq.length}bp</span>
              <button onClick={()=>removeSeq(i)} disabled={seqInputs.length<=3}
                style={{border:"none",background:"none",cursor:seqInputs.length>3?"pointer":"default",
                  color:seqInputs.length>3?"#bbb":"#e0e0e0",fontSize:15,padding:"0 2px"}}>×</button>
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

        {/* Algorithm + action buttons */}
        <div style={{display:"flex",flexDirection:"column",gap:10,minWidth:200}}>
          <div>
            <label style={{fontSize:12,color:"#666",display:"block",marginBottom:2}}>Algorithm</label>
            <div style={{display:"flex"}}>
              {[["upgma","UPGMA"],["nj","Neighbor-Joining"]].map(([val,lbl])=>(
                <button key={val} onClick={()=>{setMode(val);setPhase("idle");setInitDist(null);setSteps([]);setTree(null);setCurrentStep(-1);}} style={{
                  padding:"5px 10px",fontSize:12,border:"1px solid #ddd",
                  background:mode===val?"#222":"#fff",color:mode===val?"#fff":"#444",
                  cursor:"pointer",
                  borderRadius:val==="upgma"?"4px 0 0 4px":"0 4px 4px 0",
                  marginLeft:val==="nj"?-1:0,
                }}>{lbl}</button>
              ))}
            </div>
          </div>

          {/* Two-step button */}
          {phase==="idle"&&(
            <button onClick={handleMakeDistMatrix} style={{
              padding:"9px 16px",background:"#222",color:"#fff",
              border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13,
            }}>Make distance matrix</button>
          )}
          {phase==="dist"&&(
            <button onClick={handleBuildTree} style={{
              padding:"9px 16px",background:"#222",color:"#fff",
              border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13,
            }}>Build tree</button>
          )}
          {phase==="ready"&&(
            <button onClick={()=>{setPhase("idle");setInitDist(null);setSteps([]);setTree(null);setCurrentStep(-1);}} style={{
              padding:"9px 16px",background:"#555",color:"#fff",
              border:"none",borderRadius:4,cursor:"pointer",fontWeight:600,fontSize:13,
            }}>↺ Start over</button>
          )}

          {error&&<div style={{fontSize:11,color:"#e74c3c"}}>{error}</div>}

          {phase==="ready"&&steps.length>0&&(<>
            <div style={{display:"flex",gap:6}}>
              <button onClick={reset} style={{padding:"5px 10px",fontSize:12,border:"1px solid #ddd",borderRadius:4,background:"#fff",cursor:"pointer"}}>↺ Reset</button>
              <button onClick={doStep} disabled={playing||currentStep>=steps.length-1}
                style={{padding:"5px 10px",fontSize:12,border:"1px solid #3498db",borderRadius:4,
                  background:playing||currentStep>=steps.length-1?"#a0c4e8":"#3498db",
                  color:"#fff",cursor:playing||currentStep>=steps.length-1?"default":"pointer",fontWeight:600}}>
                Step →
              </button>
            </div>
            {!playing
              ?<button onClick={autoPlay} disabled={currentStep>=steps.length-1}
                  style={{padding:"6px 16px",background:currentStep>=steps.length-1?"#a8e6c2":"#2ecc71",
                    color:"#fff",border:"none",borderRadius:4,
                    cursor:currentStep>=steps.length-1?"default":"pointer",fontSize:12}}>▶ Auto-play</button>
              :<button onClick={stopPlay}
                  style={{padding:"6px 16px",background:"#e74c3c",color:"#fff",border:"none",borderRadius:4,cursor:"pointer",fontSize:12}}>■ Stop</button>
            }
            <div style={{fontSize:11,color:"#888"}}>Step {Math.max(0,currentStep+1)} / {steps.length}</div>
          </>)}
        </div>
      </div>

      <AlgorithmPanel mode={mode}/>

      {/* Step description */}
      {curStepData&&(
        <div style={{marginBottom:12,padding:"8px 12px",background:"#fff8e1",border:"1px solid #f39c12",borderRadius:6,fontSize:13,color:"#555"}}>
          <strong>Step {currentStep+1}:</strong> {curStepData.description}
        </div>
      )}
      {phase==="ready"&&currentStep<0&&(
        <div style={{marginBottom:12,padding:"8px 12px",background:"#f0f8ff",border:"1px solid #3498db",borderRadius:6,fontSize:13,color:"#555"}}>
          Tree computed. Press <strong>Step →</strong> or <strong>▶ Auto-play</strong> to begin merging.
        </div>
      )}

      {/* Main visualisation */}
      {initDist&&(
        <div style={{display:"flex",gap:20,flexWrap:"wrap"}}>
          {/* Left: matrix + log */}
          <div style={{flex:"0 0 auto"}}>
            <h4 style={{margin:"0 0 6px",fontSize:13,color:"#444"}}>
              {phase==="dist"?"Initial distance matrix"
                :currentStep<0?"Initial distance matrix"
                :`Working matrix after step ${currentStep+1}`}
            </h4>
            {displayDist&&displayLabels&&displayDist.length>0
              ?<DistMatrix labels={displayLabels} matrix={displayDist} highlightI={hlI} highlightJ={hlJ}/>
              :<div style={{color:"#aaa",fontSize:12,fontStyle:"italic"}}>All sequences merged.</div>
            }

            {/* Revealed merge log */}
            {revealedSteps.length>0&&(
              <div style={{marginTop:12}}>
                <h4 style={{margin:"0 0 6px",fontSize:13,color:"#444"}}>Merge history</h4>
                <div style={{fontSize:11,fontFamily:"monospace",maxHeight:160,overflowY:"auto"}}>
                  {revealedSteps.map((s,i)=>(
                    <div key={i} style={{
                      padding:"2px 6px",borderRadius:3,marginBottom:2,
                      background:i===currentStep?"#fff3cd":"#f4f4f4",
                      border:i===currentStep?"1px solid #f39c12":"1px solid transparent",
                      color:"#333",
                    }}>
                      {i+1}. {s.description}
                    </div>
                  ))}
                </div>
              </div>
            )}
          </div>

          {/* Right: tree */}
          {phase==="ready"&&(
            <div style={{flex:"1 1 300px"}}>
              <h4 style={{margin:"0 0 6px",fontSize:13,color:"#444"}}>
                {mode==="upgma"?"Dendrogram (rooted)":"Dendrogram (unrooted / NJ)"}
                {currentStep>=0?` — ${currentStep+1} of ${steps.length} merges`:""}
              </h4>
              <canvas ref={canvasRef} width={480} height={canvasH}
                style={{border:"1px solid #eee",borderRadius:6,display:"block",background:"#fff"}}/>
              <div style={{fontSize:10,color:"#bbb",marginTop:4}}>
                {mode==="upgma"
                  ?"Red = most recent merge. Horizontal axis = height (distance/2)."
                  :"Red = most recent join. Branch lengths proportional to NJ distances."}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
