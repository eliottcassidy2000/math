# Exact arbitrary-exception waiting law for the quartic alias settings

The [independent zero-exception census](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md) and [one-exception census](https://github.com/eliottcassidy2000/abstract-structures/blob/f4a671cb0698060ccb70c31b1e5fac20dce3dc42/concepts/guarded-computation/gilbreath-quartic-eight-owner-sharp-checkpoint-gaps.md) count short waiting windows. For each of the 81 maximal settings the entire arbitrary-exception law follows from a short table.

Fix a setting, Q=15015, and let m be the minimum number of successful checkpoints in one period over intercepts. Write W_s for the shortest window that guarantees s successful checkpoints for every starting j and intercept, with W_0=0. At s=e+1 it tolerates e exceptional checkpoints. Then **W_(qm+r)=qQ+W_r for 0≤r<m**. For all eight single-request settings the m-values, in the stated order 60,62,66,68,−30,−28,−24,−22, are 2,4,1,2,2,4,1,2. The fastest single request is +62 or −28, with m=4 and W_1,W_2,W_3 equal to 7007,10010,13013. No request gives W_s=1155s. Every four-request setting gives W_s=15015s.

The minimum achievable windows for each fixed request count k are given by the following period data (m; W_1,...,W_(m−1)):
- k=0: 13; 1155,2310,...,13860.
- k=1: 4; 7007,10010,13013.
- k=2: 2; 10010.
- k=3: 2; 12012.
- k=4: 1; no residual.

## Proof

For fixed intercept list all successful j in [0,Q), with (J_{i+M}=J_i+Q), where M is the list size. Its guarantee for s checkpoints is the maximum of (J_{i+s}-J_i): a window starting immediately after a checkpoint is the worst possible between those two arrivals. Because M≥m, any q blocks of m successive gaps have combined length at most qQ, so W_(qm+r)≤qQ+W_r. For equality it suffices that every residual maximum W_r can be attained at a phase with exactly m checkpoints. The replay verifies this for every nonempty setting (m≤4); W_0 works at any minimizing phase. When no request is made the mask is independent of mod 13. The clock therefore has period 1155, and a phase with exactly one hit per 1155 gives equality at every s.

For minimizing over settings, the catalogue has [13], [1,2,4], [1,2], [1,2], [1] as the m-sets for 0–4 requests. For k=1 the m=2 setting with smallest W_1 still gives W_s at least the listed m=4 setting for every s: check s=1..4 and use the common repeat length four. For k=2,3 the m=1 settings give sQ, strictly worse than the fastest m=2 one. This is a bound for a run of *all* named entries prime at repeated quartic checkpoints, except for e declared exceptions, when the entries exceed every tested divisor. It does not control unchecked subsequences or arrange actual prime witnesses.

```js
const run=()=>{

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015,m=(x,p)=>(x%p+p)%p;
const S=Array.from({length:Q},(_,s)=>s).filter(s=>D.every(d=>P.some(p=>(s+d)%p===0))).map(s=>{
let a=D.reduce((v,d,i)=>v|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
let b=N.reduce((v,d,i)=>v|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
return [s,a,b];
});
const R=Array.from({length:Q},()=>[]);
for(let j=0;j<Q;j++)R[m(j*j%Q*(j*j%Q)+3*j,Q)].push(j);
let out=[];
for(let E=0;E<256;E++){if((E>>4)&(E&15))continue;let F=255^E;
 const keep=S.filter(([s,a,b])=>(a&F)===F&&(b&E)===E).map(x=>x[0]);
 let H=0,min=Q,arg=[],total=0,wait=[0,0,0,0],cert=[];
 for(let b=0;b<Q;b++){let J=[];for(let s of keep)for(let j of R[m(s-b,Q)])J.push(j);J.sort((u,v)=>u-v);if(!J.length)throw Error("failure");
 let a=J[0]+Q-J.at(-1),lo=J.at(-1);for(let i=1;i<J.length;i++)if(J[i]-J[i-1]>a){a=J[i]-J[i-1];lo=J[i-1];}
 for(let j=0;j<J.length;j++)for(let t=0;t<4;t++){let k=j+t+1,d=J[k%J.length]-J[j]+Q*Math.floor(k/J.length);if(d>wait[t]){wait[t]=d;cert[t]=[b,J[j],J[k%J.length],J.length];}}
 if(a>H){H=a;arg=[b,lo,J.length];}min=Math.min(min,J.length);total+=J.length;
 }out.push({E,H,min,arg,total,s:keep.length,wait,cert});
}
return out;
};
const out=run();
const best=Array.from({length:5},()=>Array(4).fill(Infinity));
for(const z of out){
 const k=z.E.toString(2).replaceAll("0","").length;
 if(z.E&&z.cert.slice(0,z.min-1).some(w=>w[3]!==z.min))throw Error("residual witness");
 for(let j=0;j<4;j++)best[k][j]=Math.min(best[k][j],z.wait[j]);
}
if(JSON.stringify(best)!=="[[1155,2310,3465,4620],[7007,10010,13013,15015],[10010,15015,25025,30030],[12012,15015,27027,30030],[15015,30030,45045,60060]]")throw Error("optimized tables");
```
