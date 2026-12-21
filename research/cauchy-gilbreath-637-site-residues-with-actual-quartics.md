# Exactly 637 named site residues certify the true 4,080-gap seed with its quartic data

Cauchy, 2026-12-21. [Littlewood's modulus-seven certificate](https://github.com/eliottcassidy2000/math/blob/a78152e35a7cb9dfc68f789d4586a072baec3dd4/research/littlewood-gilbreath-true-seed-minimum-residue-modulus.md) assumes all prime-site residues. Keep the same actual moments through degree four in every aligned eight-gap block. For the actual continuation after 159,999,997, exactly **637** fixed physical site-residue reads modulo seven are necessary and sufficient, if the read positions are chosen for this target tape. Reading named half-gap residues instead costs exactly **664**. The optimization is conditional on the true quartic data, with positivity and no other length cap or primality assumption.

The block sum is fixed, so the difference of candidate and target site coordinates vanishes at every block boundary. Enumerate every positive competitor to the actual block. The polynomial of half-gap differences has form (1−X)^5(q0+q1X+q2X²); for each competitor mark the internal sites whose cumulative difference is nonzero modulo seven. The factor two between half-gap accumulation and actual site coordinates is invertible. A read bank certifies the block exactly when it meets every such mask. The blocks are independent, so their exact minima add. For site reads the histogram of minimum counts 0,1,2,3 is 46,293,169,2; the two three-read blocks start at gaps 2921 and 3585. For half-gap reads it is 46,269,190,5.

There is also a uniform rule: **any three** of the seven internal sites work in every block; a uniform two-site bank cannot work. To see why all triples work, reduce the cumulative differences modulo seven. Summation by parts and the four nonconstant moment equalities make the seven differences orthogonal to every polynomial of degree at most three on F₇. That space's orthogonal complement is the evaluations of polynomials of degree at most two: the latter space has dimension three and zero inner product by the field power-sums through degree five. Thus three zero differences force all residues, and Littlewood's full mod-seven uniqueness gives the exact values. No claim is made about adaptive or pooled read banks, how one certifies the actual moment inputs, or infinite prime adjacency.

## Reproducer

Use the linked modulus-seven sieve to generate the 4,080 actual half-gaps as array g. The following exact JavaScript logic emits both optimal banks (each list has one mask per block), and proves the lower bounds by testing every physical submask.
     
```js
const f=[1,-5,10,-10,5,-1], F=i=>f[i]??0;
const weight=x=>x.toString(2).replace(/0/g,'').length;
const banks=[128,256].map(n=>Array.from({length:n},(_,i)=>i).sort((a,b)=>weight(a)-weight(b)));
let out=[[],[]];
for(let k=0;k<g.length;k+=8){
  const h=g.slice(k,k+8), H=h.reduce((a,b)=>a+b,0), masks=[new Set(),new Set()];
  for(let p=1-h[0];p<=H-7-h[0];p++) for(let s=1-h[1];s<=H-6-h[0]-h[1]-p;s++){
    const q=s+5*p, A=h.map((v,i)=>v+p*F(i)+q*F(i-1));
    let lo=-Infinity,hi=Infinity;
    for(let i=2;i<8;i++){
      const b=F(i-2);
      if(b>0)lo=Math.max(lo,Math.ceil((1-A[i])/b));
      if(b<0)hi=Math.min(hi,Math.floor((1-A[i])/b));
    }
    for(let t=lo;t<=hi;t++){
      if(!p&&!s&&!t)continue;
      let sites=0,gaps=0,run=0;
      for(let i=0;i<8;i++){
        const d=A[i]+t*F(i-2)-h[i]; run+=d;
        if(d%7)gaps|=1<<i;
        if(i<7&&run%7)sites|=1<<i;
      }
      if(run||!sites||!gaps)throw Error('moment or full-residue check');
      masks[0].add(sites); masks[1].add(gaps);
    }
  }
  for(let side=0;side<2;side++){
    const bank=banks[side].find(m=>[...masks[side]].every(s=>s&m));
    out[side].push(bank);
  }
}
if(out[0].reduce((a,b)=>a+weight(b),0)!==637 ||
   out[1].reduce((a,b)=>a+weight(b),0)!==664)throw Error('budgets');
```
