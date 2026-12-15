# Exact onset of the sharp mod-five tent’s eventual span law

The [eventual two-slope formula](gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) is exact for every integer scale **s ≥ 16,017**, and this onset is sharp. There are exactly **50** smaller scales where its chosen template loses; there are no scales where it ties another signed word. The last exception is s=16,016: word 812 gives span 1,295,294 instead of the eventual word 87’s 1,305,304. This is an admissibility calculation, not an assertion about gaps between consecutive primes.

## Why only finitely many comparisons are needed

A shape z of sum T and translated minimum m gives span 2sT+26m. All 1024 templates come from signing the ten nonzero increments in (0,1,2,3,4,5,5,4,3,2,1,0), making the running sums and translating their minimum to zero. Admissibility tests only 2,3,5,7,11,13: there are 14 offsets, and the test at 2 is automatic. For each odd wheel prime p, when p divides s, the only allowed m is 0 mod p. Otherwise the allowed m is s times an allowed unit-scale residue (multiplication by s permutes offsets mod p). The least positive translation therefore depends only on r=s mod 15015.

The replay checks directly that each residue has precisely one minimum-sum shape: word 87 of sum 31 if 3 does not divide s, word 155 of sum 25 otherwise. Let its least translation be m_r. Any competitor has shape sum at least one bigger and least translation at least one. Thus it cannot tie or improve once s>13(m_r−1), a separate cap on each residue ray. Inside each capped ray, test each competitor only up to the largest translation consistent with tying the chosen span. This does not assume that the wheel residues are equally likely.

Among positive representatives 1,…,15015, the maximum translation 15015 occurs only at r=5005 and 10010 for word 87, and r=15015 for word 155. For either regime the period on its own residue rays is exactly 15015 (among shifts preserving the mod-three regime): the maximum set has size 2 or 1, and under a nontrivial shift of the odd modulus all point orbits have odd size bigger than one. This is another example of [a marked residue observer retaining information not apparent at low order](https://github.com/eliottcassidy2000/abstract-structures/blob/92898c3d0a05960a0f08e36ccfd0bffc9ed27be0/abstract-concepts/paley-norm-cuts-legendre-four-point-incidence.md); the CRT wheel and the elliptic trace calculation are different mechanisms.

The exceptional scales are:
```
1,5,7,9,11,13,14,18,19,21,25,33,45,55,65,77,91,99,112,117,
121,143,154,182,198,209,231,234,247,273,275,325,429,495,585,715,
847,1001,1232,1287,1456,1573,2002,2574,2717,3003,3575,6435,11011,16016
```

## JavaScript replay

```js
const ps=[3,5,7,11,13], P=15015, inc=[0,1,2,3,4,5,5,4,3,2,1,0];
const shapes=Array.from({length:1024},(_,w)=>{
  let z=[0],i=0;
  for(const d of inc)z.push(z.at(-1)+(d?((w>>i++&1)?d:-d):0));
  const lo=Math.min(...z); z=z.map(x=>x-lo);
  const wheel=ps.map(p=>{
    let mask=0;
    for(let m=0;m<p;m++){
      let t=0,b=1;
      for(const a of z){t=(t+2*(m+a))%p;b|=1<<t;}
      if(b!==(1<<p)-1)mask|=1<<m;
    }
    return mask;
  });
  return {w,T:z.reduce((a,b)=>a+b,0),wheel};
});
const M=(sh,s,max=P)=>{
  const masks=ps.map((p,i)=>{
    const u=s%p;
    if(!u)return 1;
    let m=0; for(let v=0;v<p;v++)if(sh.wheel[i]>>v&1)m|=1<<(v*u%p);
    return m;
  });
  if(masks.includes(0))return Infinity;
  let step=1;for(let i=0;i<5;i++)if(masks[i]===1)step*=ps[i];
  outer:for(let m=step;m<=max;m+=step){
    for(let i=0;i<5;i++)if(!(masks[i]>>(m%ps[i])&1))continue outer;
    return m;
  }
  return Infinity;
};
const rows=[[],[]], bad=[], tied=[];
for(let r=1;r<=P;r++){
  const j=+(r%3===0), W=shapes[j?155:87], m=M(W,r);
  if(!Number.isFinite(m))throw Error("winner inadmissible");
  rows[j].push([m,r]);
  for(const sh of shapes)if(sh.w!==W.w&&sh.T<=W.T&&M(sh,r)!==Infinity)throw Error('unexpected minimal shape');
  if(r>13*(m-1))continue;
  for(let s=r;s<=13*(m-1);s+=P){
    const want=2*s*W.T+26*m;let opt=want, wins=[W.w];
    for(const sh of shapes){
      if(sh.w===W.w)continue;
      if(sh.T<=W.T){if(M(sh,r)!==Infinity)throw Error('unexpected minimal shape');continue;}
      const limit=Math.floor((want-2*s*sh.T)/26);
      if(limit<1)continue;
      const score=2*s*sh.T+26*M(sh,r,limit);
      if(score<opt){opt=score;wins=[];}
      if(score===opt)wins.push(sh.w);
    }
    if(opt<want)bad.push({s,opt,want,wins});
    else if(wins.length>1)tied.push({s,opt,wins});
  }
}
bad.sort((a,b)=>a.s-b.s);tied.sort((a,b)=>a.s-b.s);
const periodic=rows.map(rs=>Object.fromEntries(rs.map(([m,r])=>[r%P,m])));
const periods=periodic.map((t,j)=>{
  let good=[];
  for(let d=1;d<=P;d++)if(P%d===0&&d%3===0&&Object.keys(t).every(r=>t[(+r+d)%P]===t[r]))good.push(d);
  return good;
});
if(bad.length!==50||bad.at(-1).s!==16016||bad.at(-1).opt!==1295294||tied.length)throw Error('certificate mismatch');
console.log(bad.at(-1),periods);
```
