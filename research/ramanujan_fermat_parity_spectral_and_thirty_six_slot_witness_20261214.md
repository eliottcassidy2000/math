# A 36-slot nine-error Fermat witness and a spectral parity surcharge

The [finite physical-slot construction](https://github.com/eliottcassidy2000/math/blob/b196b8fa18c2b0488489ed068930c2e5d3d13091/research/fermat_phase_parity_cut_finite_brackets_20261214.md) and [residue-sensitive weighted lower bound](https://github.com/eliottcassidy2000/math/blob/f4a8788052522b4e03d09f87d46d71525bd72330/research/fermat_phase_residue_sensitive_weighted_parity_bounds.md) leave different openings at low and high error budgets. Here are two improvements. Both keep the twelve marked large-prime slots; the mixed bounds also keep the 21 marked small-prime slots. The conclusion concerns phase recovery, not primality.

## Low budget: 29–36 additions at nine wrong replies
In the prior 37-addition bank replace {52936,126378,215651} by {11844,154754}. The minimum cross-quotient distance remains 19. Both new slots are distinct from each other and from the remaining/retained slots. See the exact list below. The prior lower bound of 29 stands. In fact this bank also has minimum distance 19 on the 96 same-cell pairs, so it works for full local-phase recovery. Searches at the higher target distances 25 and 41 did not improve the stated prior upper bounds.

The exchange search looks only at pairs that would become deficient after three deletions. The pairs with deficit two must be cut by both inserted columns; those with deficit one by at least one. Unlike a one-column replacement, this test can distribute the threatened pairs over two physical columns. Abstractly, deficit-two edges force each connected component to have two-bit words alternating between q and q XOR 11; same-parity deficit-one edges within such a component reject, opposite-parity edges are automatic. The actual witness is certified by the whole physical row table, not by this relaxation.

## High budget: optimize the cap for the formal parity cut without optimizing the physical weights
For either of the two residue-sensitive weight vectors, make a weighted graph on the 64 lifted phases, with symmetric adjacency A and total edge weight W=180160. A parity signing x in {−1,+1}^64 has cut weight
```
cut(x)=W/2−(xᵀAx)/4.
```
A rational certificate A+qI positive definite gives cut(x)≤W/2+16q, so **same-parity edges pay at least W/2−16q**. This is the adjacency form of the [spectral max-cut inequality](https://dml.cz/handle/10338.dmlcz/102386), applied only to the formal parity column, not to the physical columns. The exact positive shifts q=512 and q=501 give parity surcharges **81,888** and **82,064**, instead of 56,448 and 58,240 from minimum-edge prices. We verify the shifts by fraction-free symmetric elimination with positive pivots. Since the minimum required physical separation at an odd target 2s+1 increases by one on same-parity edges, sum the largest distinct available physical scores against (2s+1)W plus this surcharge, crediting retained slots separately.

| Wrong replies | At least this many additions, large prime alone | At least this many additions, either prime |
|---:|---:|---:|
| 100 | 380 | 374 |
| 200 | 769 | 763 |
| 500 | 1,937 | 1,932 |
| 1,000 | 3,887 | 3,882 |
| 2,000 | 7,793 | 7,788 |
| 5,000 | 19,540 | 19,535 |
| 10,000 | 39,179 | 39,174 |

These are bounds from these two particular vectors, not a replacement for stronger bounds from other vectors at individual budgets. The mixed bound at 10,000 is one larger than the original residue-sensitive debit proof. This is an exact finite sharpening, not an asymptotic slope change. Replacing qI by a diagonal constant on the four start residues is a natural next exact strengthening.

## Exact replay
```js

const P=274177,Q=2521;
const B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961], I=[440,145,406,255];
const oldB=new Set(B),oldA=new Set(A);
function sqs(p){const S=new Uint8Array(p);for(let x=0;x<p;x++)S[x*x%p]=1;return S;}
const sb=sqs(P),sa=sqs(Q);
function pp(a,n,p){let z=1;for(;n;n>>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function small(k){return I.map(i=>{const n=i+8,a=pp(2,pp(2,n-1,1260),Q),C=pp(2,2*n+3,Q),x=(a+1+C*k)%Q;return sa[(x*x%Q-a*a%Q-1+2*Q)%Q];});}
function large(k){const b=[];for(let C=2**19%P,j=0;j<64;j++,C=C*4%P){const x=(2+C*k)%P;b.push(sb[(x*x-2+P)%P]);}return b;}
const G=[];for(let g=1;g<=32;g++)for(let r=0;r<4;r++){
 const E=[];for(let i=r;i<(g===32?32:64);i+=4){const j=(i+g)%64;if((i>>2)!==(j>>2)) E.push([i,j]);}
 if(E.length)G.push([g,r,E.length,E]);}
const seen=new Uint8Array(P), mult0=[], mult1=[], columns=[], retained=new Int32Array(G.length),retainedL=new Int32Array(G.length);
function add(b,m0,m1,oL,oA,isSmall){const row=G.map(([, , ,e])=>e.reduce((z,[i,j])=>z+(b[isSmall?i%4:i]^b[isSmall?j%4:j]),0));
 if(oL||oA)row.forEach((x,k)=>{retained[k]+=x*(oL+oA);retainedL[k]+=x*oL;});
 if(m1){mult0.push(m0);mult1.push(m1);columns.push(row);}
}
for(let k=1;k<P;k++)if(!seen[k]){let m=0,j=k;for(let t=0;t<16;t++,j=j*256%P){seen[j]=1;m+=oldB.has(j);}
 add(large(k),16-m,16-m,m,0,false);}
const smallCounts=new Map();for(let k=0;k<Q;k++){const b=small(k),r=b.join("");if(!smallCounts.has(r))smallCounts.set(r,[b,0,0]);smallCounts.get(r)[oldA.has(k)?2:1]++;}
for(const [b,m,o] of smallCounts.values())add(b,0,m,0,o,true);
const F=G.map((_,i)=>Uint8Array.from(columns,row=>row[i]));
const n=columns.length;
function ledger(w,s,mixed,m,bonus=0){
 const H=new Uint32Array(1+G.reduce((z,g,i)=>z+g[2]*w[i],0)),mult=mixed?mult1:mult0;
 let max=0;for(let j=0;j<n;j++){let h=0;for(let i=0;i<G.length;i++)h+=w[i]*F[i][j];H[h]+=mult[j];if(mult[j])max=Math.max(max,h);}
 const old=w.reduce((z,x,i)=>z+x*(mixed?retained:retainedL)[i],0),D=H.length-1;
 let c=0,l=m,t=0,R=D*(2*s+1)-old+bonus;
 for(let h=max;h>0;h--){let a=Math.min(l,H[h]),b=Math.min(H[h],Math.max(0,Math.ceil(R/h)));c+=a*h;l-=a;t+=b;R-=b*h;}
 return {max,D,old,paid:c,deficit:D*(2*s+1)-old-c,bound:t};
}


const U=[79,92,93,90,96,90,82,91,89,80,100,88,98,113,89,90,78,82,103,92,99,89,84,85,83,81,103,104,102,96,76,76,94,96,100,89,92,87,113,108,105,112,99,102,95,102,106,108,109,109,90,112,99,111,97,104,103,96,96,107,91,106,82,84,81,83,126,107,96,104,93,100,98,94,83,86,82,78,87,87,71,71,103,94,94,91,92,97,95,89,105,109,107,117,89,90,87,87,89,83,98,81,102,92,89,103,88,86,86,63,86,86,103,107,92,87,86,86,96,102,102,94], V=[82,96,97,90,110,90,80,86,85,84,92,102,93,99,94,93,80,80,100,101,99,102,87,90,89,88,106,109,110,90,76,73,101,99,95,88,88,90,110,105,105,110,92,100,92,91,99,101,109,109,99,107,108,104,97,97,99,97,89,109,90,105,85,84,86,88,125,101,99,103,94,103,105,94,84,88,85,81,92,91,80,80,97,89,95,89,89,92,94,92,101,103,99,101,96,94,95,93,81,81,94,83,94,90,88,93,81,89,85,65,92,89,101,101,87,84,95,85,96,100,102,96];
function check(ok){if(!ok)throw Error("certificate");}
function positiveShift(w,q){
 const M=Array.from({length:64},(_,i)=>Array.from({length:64},(_,j)=>i===j?BigInt(q):0n));
 G.forEach((g,k)=>g[3].forEach(([i,j])=>{M[i][j]=M[j][i]=BigInt(w[k]);}));
 let prev=1n;
 for(let k=0;k<64;k++){
  const x=M[k][k];if(x<=0n)return false;
  for(let i=k+1;i<64;i++)for(let j=i;j<64;j++){
   const z=x*M[i][j]-M[i][k]*M[k][j];check(z%prev===0n);
   M[j][i]=M[i][j]=z/prev;
  }
  prev=x;
 }
 return true;
}
check(positiveShift(U,512)&&positiveShift(V,501));
const cases=[[100,380,374],[200,769,763],[500,1937,1932],[1000,3887,3882],[2000,7793,7788],[5000,19540,19535],[10000,39179,39174]];
for(const [s,loc,both] of cases){
 let vals=[false,true].map(m=>Math.max(ledger(U,s,m,0,81888).bound,ledger(V,s,m,0,82064).bound));
 check(vals[0]===loc&&vals[1]===both);
}
const witness=[164214,41295,141915,204067,252973,256070,124847,184143,210902,251730,150912,15326,54766,265250,19403,265844,199232,211387,110,169081,129056,123773,272771,13400,225486,158275,197238,9766,237439,228355,55157,161866,247623,5224,11844,154754];
check(witness.length===36&&new Set([...B,...witness]).size===48);
const C=[...B,...witness].map(large);let d=Infinity,di=Infinity;
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 const q=C.reduce((sum,row)=>sum+(row[i]^row[j]),0);
 if((i>>2)!==(j>>2))d=Math.min(d,q);else di=Math.min(di,q);
}
check(d===19&&di===19);console.log({d,di,n:witness.length,cases});

```
