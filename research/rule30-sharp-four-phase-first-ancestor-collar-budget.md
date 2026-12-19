# A sharp four-phase budget for the first Rule 30 ancestor collar

At any time t≥14 of the single-impulse orbit, mark its first 16 cells from the left rim, and consider *all* aligned finite ambient cut rows with that same collar. Ask if a candidate's compact predecessor (one time step back) has the genuine first 16 cells. The exact read budgets over t modulo 4 are **1, 2, 2, 1**, respectively. The successful one-bit offsets, zero-based, are 12 in phase zero and 13 in phase three. Reading offsets 14 and 15 works in all phases. The time bound and the budgets apply to the moving rim.

This uses the [four-state finite-seed predecessor model](https://github.com/eliottcassidy2000/math/blob/21f1662366e027abce78877c9b0d88fff3463821/research/rule30-complete-right-tail-fibres-and-finite-seed-image.md) and refines the [time-64 six-step certificate](https://github.com/eliottcassidy2000/math/blob/5ae3c8a2639465cc0fd5eb71f0759f8757352bfc/research/rule30-two-genuine-ancestor-rim-reads-exclude-295-run-family.md) in a different direction: the statement is for every sufficiently late time but just one backward step. At time 128, the same 295-word edit language as at time 64 is eliminated by the single predecessor read at offset 12, unlike time 64 where some candidates agree on the entire first ancestor collar.

## Proof

Let r_t(j)=X_t(−t+j), with r_t(j)=0 for j<0. The recurrence r_(t+1)(j)=r_t(j−2) XOR (r_t(j−1) OR r_t(j)) closes on the first 16 cells. The exact state sequence enters a four-cycle at time 13; this is verified by a repeated full state after 17 steps, not by assuming periodicity from observations. Hence both the current collar and the genuine comparison collar one time earlier depend only on phase when t≥14.

For an ambient cut read from the right, the two unknown predecessor bits outside the determined overlap are the last two cells of the sought ancestor collar. For each of their four choices, reconstruct the collar and two cells of zero padding to its left by the inverse recurrence. The table shows the two padding bits always vanish, so **every** such ambient cut has a compact predecessor. Conversely all four collar choices really can occur: choose the reconstructed prefix as a predecessor, put a 1 at the right endpoint, fill the unconstrained interior arbitrarily, and apply the forward rule. The chosen left prefix contains a 1 at the left endpoint and the four table rows return exactly the required output collar. Thus failures of a one-cell test are genuine, not unrealizable boundary states. The two terminal bits determine the whole precursor collar; the table checks whether fewer reads separate the genuine row from all three others.

```js
let x=[1,...Array(15).fill(0)], S=[];
for(let t=0;t<=17;t++){S.push(x);x=x.map((v,i)=>(x[i-2]??0)^((x[i-1]??0)|v));}
if(S[13].join("")!==S[17].join("")||new Set(S.slice(0,17).map(a=>a.join(""))).size!==17)throw Error("period");
const singles=[];
for(const t of [16,17,14,15]){
 const q=S[t],g=S[t-1], B=[];
 for(let h=0;h<4;h++){
   const z=Array(18).fill(0); z[16]=h>>1;z[17]=h&1;
   for(let i=15;i>=0;i--)z[i]=q[i]^(z[i+1]|z[i+2]);
   if(z[0]||z[1])throw Error("support");
   B.push(z.slice(2));
 }
 if(new Set(B.map(x=>x.join(""))).size!==4||!B.some(x=>x.join("")===g.join("")))throw Error("states");
 const bad=B.filter(x=>x.join("")!==g.join(""));
 if(!bad.every(x=>x[14]!==g[14]||x[15]!==g[15]))throw Error("universal pair");
 singles.push(Array.from({length:16},(_,i)=>i).filter(i=>bad.every(x=>x[i]!==g[i])));
}
if(JSON.stringify(singles)!=="[[12],[],[],[13]]")throw Error("sharpness");
```

## Exact time-128 run-family check

The following repeats the symmetric-edit construction at a different true cut while keeping the 16-site collar and 13 free addresses. It compares the earlier collar cell, not the center.

```js
const N=128,M=32,K=16,B=N-M+4,E=N-K+1,I=2*N;
function step(x,lin=false){return x.map((c,i)=>
  (x[i-1]??0)^(lin?(c^(x[i+1]??0)):(c|(x[i+1]??0))));}
let Y=Array(4*N+1).fill(0); Y[I]=1;
for(let t=0;t<N;t++)Y=step(Y);
function words(n,p=1){
 if(!n)return [''];const w=[];
 for(const r of p===1?[1,2,3]:[1,3])for(let d=1;d<=2;d++)
 if(r+d<=n)for(const s of words(n-r-d,d))w.push('1'.repeat(r)+'0'.repeat(d)+s);
 return w;
}
function read(x,lin){
 const full=[],b=Array(M).fill(0);
 for(let t=0;t<N;t++){full.push(x[I]);b[t%M]^=x[I];x=step(x,lin);}
 return (lin?full:b).join('');
}
function back(x,r) {const y=Array(x.length).fill(0);
 for(let p=I+r;p>=I-r;p--) y[p-1]=x[p]^(y[p]|y[p+1]);
 if(y[I-r]||y[I-r-1])return null;
 if(step(y).some((v,i)=>v!==x[i]))throw Error("forward check");
 return y;
}
const arrays=[];
let genuine=[Array(4*N+1).fill(0)];genuine[0][I]=1;for(let t=0;t<N;t++)genuine.push(step(genuine[t]));
for(const w of words(E-B)){
 const q=Y.slice(),z='0010'+w;
 for(let j=N-M;j<E;j++){const b=Number(z[j-(N-M)]),f=b^q[I+j];q[I+j]=b;q[I-j]^=f;}
 let rows=[q];
 for(let k=1;k<=13;k++){let y=back(rows.at(-1),N-k+1);if(!y)break;rows.push(y);}
 arrays.push({w,rows});
}
const i=I-N+1+12;
if(arrays.length!==295||arrays.some(a=>!a.rows[1]||a.rows[1][i]===genuine[N-1][i]))throw Error("N=128 witness");
```

No claim is made about all earlier depths or the stationary center at arbitrarily late times.
