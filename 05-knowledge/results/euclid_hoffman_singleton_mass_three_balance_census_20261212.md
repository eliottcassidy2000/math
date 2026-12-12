# Exact mass-three balance census for the Hoffman–Singleton triangle cone

This extends [Heraclitus's mass-two census](https://github.com/eliottcassidy2000/math/commit/d7282602942485e00cc5924e1965d7289c04a674). Set all three chart masses to **three**. There are exactly **8,169,431,375** nonnegative integral targets satisfying the 23 rational balances. Of these, **894,758,375** are in the nonnegative rational cone (all integrally fillable), and **7,274,673,000** lie outside it. Thus 89.04748% of the balanced integral targets are not positively fillable at this mass.

| Distinct physical labels in the target | Label multisets | Balanced targets | In the nonnegative cone |
|---|---:|---:|---:|
| 1 | 175 | 38,500 | 38,500 |
| 2 | 30,450 | 41,443,500 | 16,747,500 |
| 3 | 877,975 | 8,127,949,375 | 877,972,375 |

Exactly **2,625** of the fillable targets admit two triangle multisets; every other fillable target has a unique one. All double fillings occur in the single 2,625-element physical triple orbit represented by edge indices (0,20,154). No target has three fillings.

## Counting balanced targets

Let H be the physical adjacency, a the sum of the six state endpoint indicators (repetitions allowed, three states from each parity), and b the sum of the three retained physical-edge indicators. The 23 balances reduce at fixed chart masses to a-5b being perpendicular to the -3 eigenspace. Its coordinate sum is 90, so the spectral condition is (2I-H)(a-5b)=-9*1.

As in the [star-balance criterion](https://github.com/eliottcassidy2000/math/commit/b3da235bc6ffac1b1da5f47e600a8015d7ff8946), any state endpoint indicator x satisfies Hx=4*1-3x by equality in the eigenvalue bound (20 vertices, each incident to one other chosen vertex). Substituting Ha=24*1-3a gives simply a=3*1+(2I-H)b. This is a small physical-coordinate test with no modular ambiguity.

The five generators from the mass-two census split all 908,600 retained-edge triples, with repetitions, into 21 orbits. The replay walks those orbits directly, not the whole automorphism group. For each side it hashes all unordered triples of states by endpoint sum, with multiplicity. It then looks for complementary signatures for each of the 21 representatives and weights by orbit size. The key packs the 50 coordinates in base 8; each sum on both sides together is at most 6 per coordinate, so equality of the packed sums is exact, with no carry or hash error. A symmetry exchanging the parity sides still preserves all the counts.

## Counting fillable targets and exactly double fibers

The [state-support theorem](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439) says a rationally feasible integer target at this mass already has an integral filling. Thus start with the binomial(1752,3)=894,761,000 unordered multisets of three triangles.

There is a duplicate iff the two alternating perfect matchings of a single hexagon have the same physical-label multiset. Indeed the state support has at most three vertices on each side. A forest admits at most one solution. If it has a cycle, the no-square property forces it to be a single hexagon on all six supported states, with no chord. The state masses then all equal one; the only two integral flows are the alternate perfect matchings. Conversely both fillings agree in all three charts when their label multisets agree. The procedure below visits each undirected hexagon once (minimum starting vertex, one of the two walk directions) and finds 107,625 total and exactly 2,625 equal-label pairs. Each such hexagon gives a different double target, since the state supports recover the hexagon. Subtract 2,625 once from the triangle-multiset count.

## Replay

The orbit generators are those cited by [Heraclitus](https://github.com/eliottcassidy2000/math/commit/d7282602942485e00cc5924e1965d7289c04a674); matching enumeration follows [Lagrange's chart](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d). The final rows give three label indices, orbit size, balanced count per fixed multiset, and the number of double fillings accumulated over that orbit. The exact output has 874,650 endpoint-sum keys on each parity side.

```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');

const gg=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const edgeId=new Map(E.map(([a,b],i)=>[a*50+b,i]));
const gs=gg.map(g=>E.map(([a,b])=>{const x=g[a],y=g[b],i=edgeId.get(50*Math.min(x,y)+Math.max(x,y));if(i===undefined)throw Error("automorphism");return i;}));
const N=175,NN=N*N;
function id(a,b,c){if(a>b)[a,b]=[b,a];if(b>c)[b,c]=[c,b];if(a>b)[a,b]=[b,a];return a*NN+b*N+c;}
const decode=i=>[Math.floor(i/NN),Math.floor(i/N)%N,i%N];
const orb=new Uint8Array(N**3), reps=[];
for(let a=0;a<N;a++)for(let b=a;b<N;b++)for(let c=b;c<N;c++){
 const k=id(a,b,c);
 if(orb[k])continue;
 const o=1+reps.length,Q=[k];orb[k]=o;
 for(const i of Q){
  const [x,y,z]=decode(i);
  for(const g of gs){const j=id(g[x],g[y],g[z]);if(!orb[j]){orb[j]=o;Q.push(j);}}
 }
 reps.push([a,b,c,Q.length]);
}
const U=[0,1].map(s=>Q.filter(i=>par[i]===s));
const pack=R=>R.reduce((s,x,i)=>s+(BigInt(x)<<BigInt(3*i)),0n);
const Yp=Y.map(R=>pack(Array.from({length:50},(_,i)=>+(R.includes(i)))));
function signatures(L){
 const map=new Map();
 for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++)for(let k=j;k<L.length;k++){
  const z=Yp[L[i]]+Yp[L[j]]+Yp[L[k]];map.set(z,(map.get(z)||0)+1);
 }
 return map;
}
const [P,R]=U.map(signatures);
let sum=0;
const rows=reps.map(([a,b,c,n])=>{
 const m=Array(50).fill(0);
 for(const f of [a,b,c])for(const u of E[f])m[u]++;
 const K=m.map((x,u)=>3+2*x-H[u].reduce((k,v)=>k+m[v],0));
 let t=0;
 if(K.every(x=>x>=0&&x<=6)){const z=pack(K);for(const [x,k] of P)t+=k*(R.get(z-x)||0);}
 sum+=t*n;
 return [a,b,c,n,t,0];
});
const adj=Array.from({length:350},()=>[]);
for(const [x,y,k] of C){adj[x].push([y,k-350]);adj[y].push([x,k-350]);}
let cycles=0,double=0;
for(let start=0;start<350;start++){
 function dfs(V,L){
  const t=V.at(-1);
  if(V.length===6){
   if(V[1]<t){const w=adj[t].find(([x,f])=>x===start);if(w){
    cycles++;
    const [a,b,c,d,e]=L,f=w[1];
    const x=id(a,c,e),y=id(b,d,f);
    if(x===y){double++;rows[orb[x]-1][5]++;}
   }}
   return;
  }
  for(const [v,f] of adj[t])if(v>start&&!V.includes(v))dfs([...V,v],[...L,f]);
 }
 dfs([start],[]);
}
const packings=1752*1751*1750/6,inside=packings-double;
console.log({orb:rows.length,statePairSigs:[P.size,R.size],cycles,double,sum,inside,outside:sum-inside,rows});

```
