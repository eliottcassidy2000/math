# Length 29, distance 14: diameter at most 23 forces at least 19 far pairs

December 19, 2026. This is a finite coding constraint for the uniform translated row-73 measurement model (64 reports to distinguish), not a result about Gilbreath’s conjecture. It builds on the [parity-character certificate](https://github.com/eliottcassidy2000/math/blob/48a326643b79d8e443f0910095eea952c81f4d3a/research/heraclitus-gilbreath-length29-parity-character-diameter22.md). The [independent complement bound](https://github.com/eliottcassidy2000/math/blob/d95a3165ba1a000bb0e2feea6bdcbffe16ae3356/research/gauss-gilbreath-row73-length29-at-most-sixteen-complement-pairs.md) looks at the other end, where distance 29 can occur.

**Theorem.** A set of 64 binary words of length 29, pairwise distances at least 14 and at most 23, has at least 19 unordered pairs at distance 22 or 23. No linearity or complement assumption. The unrestricted existence question remains unresolved.

## Global filtering

Let N_d count unordered pairs at distance d. Write E=N_22+N_23. For binary Hamming Krawtchouk polynomials K_j, every moment M_j=64 K_j(0)+2 Σ_d N_d K_j(d) is nonnegative: it sums squares of the corresponding character sums. The previous polynomial 90+50K_1+9K_2+K_27 implies

    72N15 +160N16 +176N17 +160N18 +152N19 ≤ 320E−40N23−5120.

Thus E≥16. If the minority word parity has size k, odd-distance pairs total k(64−k), fixing N21 after the other odd counts are chosen. With E≤18 one small integer enumeration suffices: run N23=0..E, the five cost-bounded lower counts, k=0..32, and solve the affine bounds M1,M2,M27≥0 on N20 (the total pair count fixes N14). Check the remaining nonnegative moments. The replay below leaves exactly 11 profiles (1,2,8 by E), all of a single word parity; in particular N23=N21=0. The only possible counts other than 14,20 and 22 are at 16 and 18.

## Local filtering

Represent words by their sign vectors w. Define s_i=(Σ_w w_i)/2 and s_ij=(Σ_w w_i w_j)/2; these are integers with Σ s_i²=M1/4 and Σ s_ij²=M2/4. At a word let t=Σ s_i w_i and u=Σ_{i<j}s_ij w_i w_j. Write (a,b,e16,e18) for its neighbor counts at distances (20,22,16,18). Summing the coordinate characters against that word, with the self-term included, gives
     
    6a+8b+2e16+4e18 = 46−t,
    u = −8−5t+16b−8(e16+e18).

The second formula follows by eliminating a in the degree-two character sum. Put e=e16+e18. A word is ordinary if e=0.

* **M1/4=0.** All ordinary words have b≡2 mod 3, hence b≥2. At most eight words are not ordinary in any listed profile. Thus Σ b≥112, versus the permitted 2E≤36.
* **M1/4=2.** Exactly two s_i are ±1. Orient these signs to be +1 and let v be their reoriented s_ij. The number of words with t=0 is 32−v and the number with t=2 is 17+v/2, by the two first-order sums and their cross sum. From the first local equation ordinary words with t=0 need b≥2 and those with t=2 need b≥1. Treating all words as ordinary would give a sum lower bound 81−3v/2; subtract at most 16 to allow up to eight exceptional endpoints. Here v²≤M2/4≤22, so the lower bound still exceeds 36.
* **M1/4=4.** The only such profile has one distance-18 edge and M2/4=4. At either endpoint of that edge t is even with |t|≤4 (one s_i=±2 or four ±1), and |u|≤Σ |s_ij|≤Σ s_ij²=4. The two local equations now require 6a+8b=42−t and |−16−5t+16b|≤4. No nonnegative integer a,b works for t=−4,−2,0,2,4; the replay checks these five cases.

No profile survives. A two-point distance LP alone admits E=16, so the new exclusion really uses local character information and exact word parity, not a rounding of that LP.

## Replay

Each row printed is (E,N16,N18,N20,M1/4,M2/4). Nonnegative integer arithmetic is only used on the small ranges shown; no solver or external data is needed.

```js
const K = Array.from({length:30}, (_,d) => {
  const a=[1,29-2*d];
  for (let j=1;j<29;j++) a.push(((29-2*d)*a[j]-(30-j)*a[j-1])/(j+1));
  return a;
});
const loss=[72,160,176,160,152], r=[];
for(let E=16;E<=18;E++) for(let n23=0;n23<=E;n23++){
  const budget=320*E-40*n23-5120;
  function scan(m,cost){
    if(cost>budget)return;
    if(m.length<5){
      for(let i=0;cost+i*loss[m.length]<=budget;i++)scan([...m,i],cost+i*loss[m.length]);
      return;
    }
    for(let k=0;k<=32;k++){
      const n21=k*(64-k)-n23-m[0]-m[2]-m[4];
      if(n21<0)continue;
      const D=[2016-E-n21-m.reduce((a,b)=>a+b,0),...m,0,n21,E-n23,n23];
      const js=[1,2,27];
      const M0=js.map(j=>64*K[0][j]+2*D.reduce((u,v,i)=>u+v*K[i+14][j],0));
      const slope=js.map(j=>2*(K[20][j]-K[14][j]));
      let lo=0,hi=D[0];
      slope.forEach((s,i)=>{
        if(s>0)lo=Math.max(lo,Math.ceil(-M0[i]/s));
        else if(s<0)hi=Math.min(hi,Math.floor(-M0[i]/s));
        else if(M0[i]<0)hi=-1;
      });
      for(let n20=lo;n20<=hi;n20++){
        const p=[D[0]-n20,...D.slice(1,6),n20,...D.slice(7)];
        const M=K[0].map((w,j)=>64*w+2*p.reduce((u,v,i)=>u+v*K[i+14][j],0));
        if(M.some(x=>x<0))continue;
        if(k!==0)throw Error('mixed profile');
        r.push([E,p[2],p[4],p[6],M[1]/4,M[2]/4]);
      }
    }
  }
  scan([],0);
}
for(let t=-4;t<=4;t+=2)for(let b=0;b<=63;b++){
  const x=42-t-8*b;
  if(x>=0&&x%6===0&&Math.abs(-16-5*t+16*b)<=4)throw Error('marked endpoint');
}
console.log(r);
```
