# A stabilized p=31 tensor gives either a strict jump or a realized corridor obstruction

The [depth-bounded endpoint tensor](https://github.com/eliottcassidy2000/math/blob/301618c97622f205216bee5b29c68e175eff3b4d/research/lonely-runner-p31-kleene-arithmetic-endpoint-tensor.md) leaves 3,661 sign charts at exact numerical fixed points. Combining *the same* strict blocker with a closed subset extracted from the tensor gives seven further exclusions. On the other 3,654 charts, the final tensor has a constructive local interpretation: actual integral speed tuples exist with all of its sufficient corridor tests blocked. This last statement is about those tests, not the Lonely Runner property.

## Exact jump rule

Write H_i=M/v_i. A counterexample to the endpoint tests must satisfy: for every source i and either ray s, some target j has H_i>w_(i,s,j) H_j. Let D be any valid lower vector for H. Define the normalized edge weights `R_(i,s,j)=w_(i,s,j)D_j/D_i`. Fix λ>1. Keep a set S of vertices only if for every i∈S there is a ray all of whose **internal** weights are ≥1 and all of whose **external** weights are ≥λ. Equivalently discard all rays having any weight <1 and then require every target of a weight <λ to stay in S. The largest such set is obtained by repeated deletion; every nontrivial deletion reduces its size.

For nonempty S choose i minimizing H_i/D_i on S. An internal target of the chosen ray cannot block strictly, since R≥1 and the target has no smaller ratio. An external blocker gives H_i/D_i>λ because H_j/D_j≥1. Thus all D_i for i∈S can be multiplied by λ. Only search thresholds equal to actual edge weights >1, retaining exact rational comparisons. The new bound is valid even where the previous monotone contraction had stopped. This uses no assumption that independent children choose compatible unmarked targets; the inequalities involve one physical speed tuple throughout.

## What an empty core means at a stagnant vector

When D is stagnant and the fastest test has not rejected, form the above core at a cutoff just above 1 (take the smallest weight strictly above 1). If the core is empty, record deletion ranks, starting at zero. For each ray, either there is already an edge of weight <1, or at deletion it has an edge of weight 1 to a vertex of **smaller** rank. Perturb H_i to D_i(1+ε)^(rank_i). Every chosen tight edge becomes a strict blocker, and for sufficiently small ε every chosen strict edge remains strict. The fastest vertex has rank zero since both rays already have strict blockers there. A still smaller positive perturbation of other coordinates breaks maximum ties and can make all speeds distinct. Scale large and round to the specified residues modulo 31; since the comparisons are strict, this preserves them. This gives a real **and** integral realization for the corridor obstruction. It does not guarantee that all tested endpoints are bad after a runner wraps outside its corridor.

For a concrete chart with signs 2 and 6 negated, this construction even gives fifteen distinct speeds defeating all 30 actual endpoints, not just the corridor inequalities:
```
31000001,30999967,30999941,14076794,14076795,30999963,27325577,
30999946,29704953,30999948,30999949,30999950,30999951,30999952,30999953.
```
Nevertheless t=1/(2·31000001) is lonely; these speeds are all between M/8 and M. Thus the unmarked closure and an unrestricted lonely witness are genuinely different observations. One can add a speed-spread mark (the first-lap argument already demands a much slower runner), but the theorem here claims only what the stated tensor checks.

## Exact replay

```js
function solveAll(steps=150){
const inv=Array(31);for(let x=1;x<31;x++)for(let y=1;y<31;y++)if(x*y%31===1)inv[x]=y;
const Q=705n,gcd=(a,b)=>b?gcd(b,a%b):a,less=(a,b)=>a[0]*b[1]<b[0]*a[1];
const bins={plain:0,jump:0,residual:0,timeout:0}, examples={};
for(let m=0;m<16384;m++){
 const r=Array.from({length:15},(_,i)=>i&&(m>>(i-1)&1)?30-i:i+1);
 const W=r.map((x,i)=>r.map((y,j)=>{if(i===j)return null;let z=y*inv[x]%31,R=z>15?31-z:z;return z>15?[47n*BigInt(16*R-31),15n*BigInt(465-16*R)]:[47n*BigInt(465-16*R),15n*BigInt(16*R-31)];}));
 let f=Array(15).fill(1n),b=1n,hist=[],done=false;
 for(let h=1;h<=steps;h++){
  const B=b*Q,q=[];let rejection=false;
  for(let i=0;i<15;i++){let a=null,c=null;for(let j=0;j<15;j++)if(i!==j){let x=W[i][j][0]*f[j],y=W[i][j][1]*f[j];if(a===null||x<a)a=x;if(c===null||y<c)c=y;}
   let t=a>c?a:c;if(!i&&(f[i]>b||t>=B)){rejection=true;break;} q.push(t>B?t:B);
  }
  if(rejection){bins[hist.length?'jump':'plain']++;if(hist.length&&!examples.jump)examples.jump={m,h,hist};done=true;break;}
  if(!q.every((x,i)=>x===Q*f[i])){const g=q.reduce(gcd,B);f=q.map(x=>x/g);b=B/g;continue;}
  const rays=W.map((row,i)=>[0,1].map(s=>row.map((a,j)=>j===i?null:[a[s]*f[j],Q*f[i]])).filter(row=>row.every(x=>!x||x[0]>=x[1])));
  const levels=rays.flat(2).filter(x=>x&&x[0]>x[1]).sort((a,b)=>less(a,b)?-1:less(b,a)?1:0);
  function core(level,wantRanks=false){let M=32767,round=0,ranks=Array(15).fill(-1);
   for(;;){let N=0;for(let i=0;i<15;i++)if(M>>i&1){if(rays[i].some(row=>row.every((x,j)=>!x||(M>>j&1)||!less(x,level))))N|=1<<i;else ranks[i]=round;}
    if(M===N)return wantRanks?{M,ranks}:M;M=N;round++;
   }
  }
  let lo=0,hi=levels.length,best=0,at=null;
  while(lo<hi){const k=(lo+hi)>>1,S=core(levels[k]);if(S){best=S;at=levels[k];lo=k+1;}else hi=k;}
  if(!best){
   if(levels.length===0&&rays.some(R=>R.length))throw Error("unhandled all-neutral");
   bins.residual++;if(m===17||!examples.residual)examples.residual={m,r,D:f.map(String),den:String(b),peel:core(levels[0],true)};done=true;break;
  }
  let g=gcd(at[0],at[1]),a=at[0]/g,d=at[1]/g;hist.push({S:best,a:String(a),d:String(d)});
  f=f.map((x,i)=>x*((best>>i&1)?a:d));b*=d;g=f.reduce(gcd,b);f=f.map(x=>x/g);b/=g;
 }
 if(!done)bins.timeout++;
}
return {bins,examples};
}
const out=solveAll();
const {plain,jump,residual,timeout}=out.bins;
if(plain!==12723||jump!==7||residual!==3654||timeout)throw Error(JSON.stringify(out));
const V=[31000001,30999967,30999941,14076794,14076795,30999963,27325577,30999946,29704953,
30999948,30999949,30999950,30999951,30999952,30999953].map(BigInt);
const dist=(a,m)=>{const r=(a%m+m)%m;return r<m-r?r:m-r};
for(const v of V){
 let ai=1n;while(ai*v%31n!==1n)ai++;
 for(const e of [15n,-47n]){
   const d=496n*v,a=16n*ai*v+e;
   if(V.every(w=>16n*dist(a*w,d)>=d))throw Error("an endpoint survives");
 }
}
if(V.some(w=>16n*dist(w,2n*V[0])<2n*V[0]))throw Error("main witness fails");
```

This combines the [finite endpoint core](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-endpoint-cycle-formal-s384.md), [same-index directionality](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/micro_macro_descent_atlas_20261205/README.md), and the [mixed-angle tensor comparison](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md). Kleene’s recursion theorem can name the checker as before; the deletion rank and finite search budget remain its separate termination arguments. No p=31 clearance or full conjecture proof follows.
