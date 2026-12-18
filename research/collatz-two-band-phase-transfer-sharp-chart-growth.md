# A two-band Collatz compiler without a prescribed band word

**Proved:** A two-state transfer counts the homogeneous phase charts for paths staying in [m,4m). The charts yield an affine integer population upper bound, not a cycle exclusion.

Start with the [finite-carry phase compiler](https://github.com/eliottcassidy2000/math/blob/901c38558d49132d1f6a55f6e5bc182192475498/research/collatz-marked-bands-six-billion-step-farey-horizon.md) and its hypotheses m >= 2^64 and r <= 6,586,818,669. Normalize terminal height to y in [1,2) and record its band b. On the homogeneous rail put c_j=ceil(log2(3^j/y)), c_0=0. Its cuts are 3^j/2^floor(log2(3^j)). In one cell between cuts set d_j=c_j-c_(j-1). A reverse step from band k to band i requires halving exponent d_j+i-k, so it works precisely when this number is positive.

The two populations are indexed by the current backward band. A step with d=1 acts by B=[[1,0],[1,1]], and a step with d=2 acts by A=[[1,1],[1,1]]. Start with the unit vector in the terminal band. For each ideal phase cell and terminal band this counts exactly the admissible homogeneous band words, without naming the bands in advance. For w consecutive bands the transfer has w rows: its (i,k) entry is 1 iff d+i-k>=1. As in the [November converse refinement](https://github.com/eliottcassidy2000/math/blob/9cdedd8829180c3dcb884591f5d4d9a0ba45779f/05-knowledge/results/perpendicular_refinement_20261116/DIVISOR.md), retain the transverse state before pooling: equal normalized phases do not imply equal band transitions.

The two-band homogeneous count has a sharp exponential rate. The A frequency is alpha=log2(3)-1 up to a discrepancy of one in any block, and the B's are isolated by alpha>1/2. Between consecutive A's the scalar is 2 without a B and 3 with a B (AA=2A and ABA=3A). The edge factors are bounded. Thus each phase cell and terminal band has order lambda^r admissible band words, uniformly, where lambda=2^(2alpha-1)*3^(1-alpha)=1.7749075... . Summed over the whole phase bank the count is of order (r+1)*lambda^r. This does not assert that the words all occur at one integer height.

## Counting primitive affine starts

For an ideal phase cell I and terminal band b let N(I,b) be its homogeneous count. Along an actual affine trajectory the compiler preserves the order of the thresholds; its realized set of flags is therefore that of one ideal cell. In physical terminal coordinates each threshold moves right by a factor of at most (1+1/(3m))^r. Since 4m*((1+1/(3m))^r-1) < 4r under the hypotheses, the relevant terminal interval has length at most 2^b*m*|I|+4r. The lower bound does not move left. Assign exact threshold equalities to the right-hand cell, as prescribed by the ceiling; allowing closed bounds when counting does no harm. The grid compiler link supplies the carry-order premise for actual affine paths, not a claim about arbitrary independent real corrections.

For a fixed halving word, odd starts lie in one residue modulo 2^(H+1), where H is the total halving count (the last odd congruence implies all earlier valuations by reduction), so odd terminals have spacing 2*3^r. Excluding starts divisible by 3 removes one of every three successive positions. In an interval of length L this leaves at most 4/3+L/3^(r+1) positions, because any n consecutive slots retain at most 2n/3+2/3. Therefore, with A_r=sum N(I,b) and B_r=sum 2^b*|I|*N(I,b), the number P_r of r-step primitive surviving starts satisfies

    P_r <= (4/3+4r/3^(r+1))*A_r + m*B_r/3^(r+1).

A cycle with k odd sites, s outside the collar and e exits satisfies k-s <= re+P_r: a nonsurviving collar start lies within r positions before its first exit. No cycle site is divisible by 3 since it has a predecessor. At r=40 the additive term is < 1,028,529,653,761 and the coefficient of m is < 7.15e-10. The baseline that counts all 2^r parity words independently has coefficient (2/3)^r > 9e-8: for a fixed parity its continuous branch intervals have disjoint images since (12m+1)/(3m+1)<4, and each next map adds at most one cut. The weighted phase compiler thus saves more than a factor 125 in this width term. The additive term and the separate minimum-height bound still matter.

## Exact replay

The returned width numerator has denominator scale. The replay checks the transfer by direct homogeneous inverse enumeration for 1–3 bands in every phase cell through depth nine.

```js
function bank(r, bands=2, verify=false) {
  const cuts=[[1n,1n],[2n,1n]], P=[1n], scale=1n<<BigInt((3n**BigInt(r)).toString(2).length-1);
  for(let i=1;i<=r;i++) {
    const p=3n*P[i-1]; P.push(p);
    cuts.push([p,1n<<BigInt(p.toString(2).length-1)]);
  }
  cuts.sort(([a,b],[c,d])=>a*d<c*b?-1:1);
  let count=0n, width=0n;
  for(let j=0;j+1<cuts.length;j++) {
    const [p,q]=cuts[j], [u,v]=cuts[j+1];
    const cut=(u* (scale/v) - p*(scale/q));
    const ds=[]; let prev=0;
    for(let i=1;i<=r;i++) {
      const z=P[i]*q;
      let c=z.toString(2).length-p.toString(2).length;
      if((p<<BigInt(c))<z)c++;
      ds.push(c-prev); prev=c;
    }
    for(let b=0;b<bands;b++) {
      let V=Array.from({length:bands},(_,a)=>BigInt(a===b));
      for(const d of ds) V=V.map((_,i)=>V.reduce((s,f,k)=>s+(d+i-k>=1?f:0n),0n));
      const n=V.reduce((s,f)=>s+f,0n);
      if(verify){
        const p0=p*v+u*q,q0=2n*q*v, lo=q0, hi=q0*(1n<<BigInt(bands));
        function dfs(x,y,l){
          if(!l)return 1n;
          let sum=0n;
          for(let a=1;a<=bands+1;a++){
            const xx=x*(1n<<BigInt(a)),yy=y*3n;
            if(xx*q0>=lo*yy&&xx*q0<hi*yy)sum+=dfs(xx,yy,l-1);
          }
          return sum;
        }
        if(dfs(p0*(1n<<BigInt(b)),q0,r)!==n)throw Error("inverse mismatch");
      }
      count+=n; width+=n*cut*(1n<<BigInt(b));
    }
  }
  return [count,width,scale];
}
for(let r=0;r<=9;r++)for(let q=1;q<=3;q++)bank(r,q,true);

const [A,B,S]=bank(40), Q=3n**41n;
if(A!==771397240320n || B!==240239390349143839752027211968n)
  throw Error("depth 40 totals");
if(1000000000000n*B>=715n*S*Q)throw Error("width coefficient");
if((4n*Q+480n)*A>=3n*Q*1028529653761n)throw Error("additive");
```
