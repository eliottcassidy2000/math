# Fermat phase: 19 reads after relaxing the slot geometry

**Exact separation of models.** The phase n mod 20,160 is a Cartesian product of 1260 and 16 address states. In the model allowing arbitrary yes/no questions about either one of those coordinates, **19 adaptive questions** with one incorrect reply are necessary and sufficient. This does **not** give a 19-read protocol for the actual Fermat slots: at the larger prime, no nonconstant raw slot depends only on the canonical 16-state quotient coordinate. On the 64 local phases, the nearest quotient-only table to any nonzero raw slot differs in at least **10** positions, an exact bound attained at 32 slots.

The actual [20-read decoder on the original 31 slots](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) and the [31-slot fixed bank](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) are separate. Read the [near-square phase card](https://github.com/eliottcassidy2000/abstract-structures/blob/c52e388a2f8e4c551c2193d913262f4f1d7fa9c0/concepts/fermat-bott-clock/near-square-probe-exact-period.md) for the distinction between a phase report and a primality test. The query state transfers from the [one-lie tournament reads](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa), keeping the unused and spent discrepancy registers separate instead of summing them.

## Exact product relaxation

Put i=(n−8) mod 1260, j=(n−8) mod 64, and b=floor(j/4). Compatibility means j=4b+(i mod 4), so (i,b) ranges over the full 1260 by 16 rectangle. In the relaxation a question may test any subset of one factor but not both simultaneously.

Along a transcript the allowed states for each coordinate have a clean class (zero disagreements in its own questions) and a spent class (one). Let their sizes be (a,b',c,d), grouped as (a,b') and (c,d) for the two factors. The feasible phases consist of a clean–clean rectangle of size ac and two spent rectangles of sizes b'c and ad. The spent–spent rectangle is not allowed. At a node with r questions left the transcript sphere bound is (r+1)ac+b'c+ad≤2^r. This is necessary even for adaptive questions by padding all paths to a common length and observing that each clean phase could produce r+1 distinct transcripts, while each spent phase has exactly one.

A query in factor one may put any x clean and y spent values on its yes side. Its exact children have factor-one ledgers (x,y+a−x) and (a−x,b'−y+x), respectively; the second factor is unchanged. The model is invariant under permutations within each of the four classes, so the counts are sufficient state data. When a clean coordinate class vanishes, the surviving phases are a one-lie-spent rectangle and need exactly the sum of the two rounded-up binary logarithms; the adversary answers to keep the larger factor subset, and separate balanced search attains it. The replay below proves feasibility at r=19, with 31 distinct nonterminal states inspected after the volume screen in this run. Fewer than 19 fail the global sphere bound: 20,160·19>2^18. For just one known mod-four class, the 315-by-16 rectangle needs exactly 17 (also checked).

## Raw-slot obstruction to importing the quotient questions

At p=274177, ord_p(2)=128, so for n≥8 we have a=1 and C=2^(2n+3). Write q_k(j) for the square-including-zero bit of (2+Ck)²−2. For a fixed quotient index b, let v_b be the number of ones at j=4b,4b+1,4b+2,4b+3. The exact minimum Hamming distance to an arbitrary quotient-only bit is
```
sum_{b=0}^{15} min(v_b,4−v_b).
```
Each block independently chooses its majority bit. A zero cost is necessary for the raw query to implement a question about the canonical quotient alone. Slot zero is the constant one bit (2 is a square). For nonzero k, multiplying k by 256 shifts j by four and permutes the blocks. The raw scan therefore uses one representative of each orbit of length 16; two orbits achieve cost ten, and the smallest attaining slot is 11887. The replay checks the entire histogram.

Thus an argument based only on independent address coordinates cannot raise the adaptive lower bound to 20: that relaxed model already reaches 19 without asking mixed questions. But the strategy is not a physical 19-read certificate, because its nontrivial quotient questions do not exist as single raw slots. This obstruction is specific to the canonical quotient coordinate, not a proof that no different organization of the raw queries can work in depth 19.

## Replay

```js
function liarRectangle(A,B,H){
const P=Array.from({length:40},(_,i)=>2**i);
const lg=n=>n<=1?0:32-Math.clz32(n-1);
let nodes=0,seen=new Map,stat=Array(H+1).fill(0);
function wt(a,b,c,d,r){return (r+1)*a*c+b*c+a*d;}
function go(a,b,c,d,r){
 nodes++; if(wt(a,b,c,d,0)<=1)return true;
 if(r<1||wt(a,b,c,d,r)>P[r])return false;
 if(!a)return lg(b)+lg(c)<=r;
 if(!c)return lg(a)+lg(d)<=r;
 if(a>c||(a===c&&b>d)){[a,b,c,d]=[c,d,a,b];}
 const key=[a,b,c,d,r].join();if(seen.has(key))return seen.get(key);stat[r]++;
 let opts=[];
 function push(a,b,c,d,side){
  // Child weight is (r-1)c*x + d*x + c*y + c*a for x clean and y old-spent yes.
  const k=(r-1)*c+d;
  for(let x=0;x<=a;x++){
   const ylo=Math.max(0,Math.ceil((k*(a-x)+c*b+c*a-P[r-1])/c));
   const yhi=Math.min(b,Math.floor((P[r-1]-k*x-c*a)/c));
   for(let y=ylo;y<=yhi;y++){
    if(2*x<a||(2*x===a&&2*y<b))continue;
    if((x===a&&y===b)||(x===0&&y===0))continue;
    const l=k*x+c*y+c*a,h=k*(a-x)+c*(b-y)+c*a;
    opts.push([Math.max(l,h),side,x,y,l<h]);
   }
  }
 }
 push(a,b,c,d,0);push(c,d,a,b,1);opts.sort((x,y)=>x[0]-y[0]);
 for(const [v,s,x,y,hi] of opts){
   const [p,q,t,u]=s?[c,d,a,b]:[a,b,c,d];
   const one=[x,y+p-x,t,u,r-1],zero=[p-x,q-y+x,t,u,r-1];
   if(hi?go(...zero)&&go(...one):go(...one)&&go(...zero)){seen.set(key,true);return true;}
 }
 seen.set(key,false);return false;
}
let ok=go(A,0,B,0,H);
return {A,B,H,ok,nodes,states:seen.size,stat};
}
function orbit(){
 const p=274177,sq=new Uint8Array(p),seen=new Uint8Array(p),hist=Array(33).fill(0);
 for(let t=0;t<p;t++)sq[t*t%p]=1;
 let best=33,first=-1,count=0;
 for(let k=1;k<p;k++)if(!seen[k]){
   let x=k;
   for(let t=0;t<16;t++){if(seen[x])throw Error("orbit");seen[x]=1;x=x*256%p;}
   if(x!==k)throw Error("orbit length");
   let d=0,C=2**19%p;
   for(let j=0;j<16;j++){
    let v=0;for(let r=0;r<4;r++){let y=(2+C*k)%p;v+=sq[(y*y-2+p)%p];C=4*C%p;}
    d+=Math.min(v,4-v);
   }
   if(d<best){best=d;first=k;count=0;}
   if(d===best)count++;
   hist[d]+=16;
 }
 hist[0]=1;
 return {best,first,count,hist};
}
const a=liarRectangle(1260,16,19),b=liarRectangle(315,16,17),c=orbit();
if(!a.ok||a.states!==31||!b.ok||b.states!==37||c.best!==10||c.first!==11887||
 c.count!==2||String(c.hist)!=="1,0,0,0,0,0,0,0,0,0,32,192,544,1184,3184,8160,11520,20768,30720,39520,40640,41376,30480,21056,13760,7296,2720,736,288,0,0,0,0")
 throw Error("certificate");
console.log(a,b,c);
```
