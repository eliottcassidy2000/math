# The sharp-width mod-five span law separates distinct shapes by at least 30,030

The [two-slope law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) chooses word 87 when 3 does not divide the scale and word 155 otherwise. The [exact onset certificate](https://github.com/eliottcassidy2000/math/blob/dc03ba178e9d47ec3536d30e4a8c8116e87a067c/research/gilbreath-torsion-tent-sharp-scale-law-onset.md) puts onset at 16,017. How much room is there for a *different shape*, irrespective of its translation?

For s >= 16,017 define G(s) as the least span of an admissible word other than the designated word, minus the optimal span. A word is compared at its own least positive admissible translation. The following uniform constants and affine bounds are sharp on the stated domains:

| Regime | Sharp uniform G(s) floor | Witness (s, competitor, its m, optimal m) | Sharp bound at smallest slope difference |
|---|---:|---|---|
| 3 does not divide s | 130130 | (26026, 812, 3003, 12012) | 14s - 234234 |
| 3 divides s | 30030 | (18018, 171, 3003, 6006) | 2s - 6006 |

The first affine bound attains equality at s=31031 and on its entire subsequent residue ray modulo 15015. The second attains equality at s=18018; this witness has shape excess 3, not 1. The smallest slopes 14 and 2 are themselves attained along unbounded residue rays, so no larger slope can be used with a fixed intercept on the given regime. These are margins between **different shapes**, not between two translations of the same word. In particular an additive uncertainty strictly less than half the relevant margin per shape cannot reorder the winning shape. No prime occurrence or Gilbreath proof follows.

## Exact certificate

For each unsigned increment profile with a choice of the ten nonzero signs, translate the shape z to minimum zero. Tabulate the allowed m modulo each wheel prime as a function of s mod p. At s=0 mod p precisely m=0 mod p works: there are fourteen cumulative offsets, so nonzero m yields all residues. For p>13 the fourteen offsets cannot exhaust a prime; modulo 2 all offsets are zero. Combine the five masks by taking the least positive representative of their intersection, or Infinity if none. Consequently for each residue r mod 15015 and competitor w the span difference equals
```
2s(T_w - T_*) + 26(m_w(r) - m_*(r)).
```
All viable competitors have positive shape excess; subtracting the corresponding comparison slope (14 or 2) leaves a nonnegative slope. It therefore suffices for both types of bound to compare at the first s >= 16017 on each ray, not to scan a growing range. The replay also separately checks for ties with the designated template on every positive scale and finds none.

```js
const result = (()=>{
const P=15015, ps=[3,5,7,11,13], inc=[0,1,2,3,4,5,5,4,3,2,1,0], memo=new Map();
const ws=Array.from({length:1024},(_,w)=>{
let z=[0],i=0;for(const q of inc)z.push(z.at(-1)+(q?((w>>i++&1)?q:-q):0));
const h=Math.min(...z);z=z.map(x=>x-h);
const tab=ps.map(p=>{
let mask=0;for(let m=0;m<p;m++){let x=0,b=1;for(const q of z){x=(x+2*(m+q))%p;b|=1<<x;}if(b!==(1<<p)-1)mask|=1<<m;}
return Array.from({length:p},(_,s)=>s?Array.from({length:p},(_,m)=>mask>>m&1?1<<((m*s)%p):0).reduce((a,b)=>a|b,0):1);
});
return {w,T:z.reduce((a,b)=>a+b,0),tab};
});
const get=(a,b,c,d,e)=>{
if(!(a&&b&&c&&d&&e))return Infinity;
const k=a+8*(b+32*(c+128*(d+2048*e)));
if(memo.has(k))return memo.get(k);
let m=1;while(!((a>>(m%3))&(b>>(m%5))&(c>>(m%7))&(d>>(m%11))&(e>>(m%13))&1))m++;
memo.set(k,m);return m;
};
let affine=[[Infinity],[Infinity]], slopes=[Infinity,Infinity];let gap=[Infinity], gapBranches=[[Infinity],[Infinity]], gapSame=[Infinity];let lastByBranch=[0,0], exceptions=new Set();let bad=[0],tie=[0],winningMax=[0,0],freq=[{},{}],unique=[0,0],counts=[0,0];
for(let r=1;r<=P;r++){
const [a,b,c,d,e]=ps.map(p=>r%p);
const read=o=>get(o.tab[0][a],o.tab[1][b],o.tab[2][c],o.tab[3][d],o.tab[4][e]);
const win=ws[a?87:155],mw=read(win),j=a?0:1;let isBad=false,isTie=false;
winningMax[j]=Math.max(winningMax[j],mw);freq[j][mw]=(freq[j][mw]??0)+1;
for(const o of ws)if(o!==win){
const m=read(o),delta=o.T-win.T;
if(!Number.isFinite(m))continue;
const s=r+P*Math.ceil((16017-r)/P), v=2*s*delta+26*(m-mw);
slopes[j]=Math.min(slopes[j],delta);
const x=v-2*s*(j===0?7:1);
if(x<affine[j][0])affine[j]=[x,s,r,o.w,delta,m,mw];
if(delta<(j===0?7:1))throw Error('small slope');
if(v<gap[0])gap=[v,s,r,o.w,o.T,m,mw];
if(v<gapBranches[j][0])gapBranches[j]=[v,s,r,o.w,o.T,m,mw];
if(m>=mw)continue;
if(delta<=0)throw Error("not unique at "+r);
const top=Math.floor((13*(mw-m)-1)/delta);
const k=r+P*Math.floor((top-r)/P);
if(k>0){isBad=true;lastByBranch[j]=Math.max(lastByBranch[j],k);for(let s=r;s<=k;s+=P)exceptions.add(s);if(k>bad[0])bad=[k,r,o.w,o.T,m,mw];}
const q=13*(mw-m)/delta;
if(Number.isInteger(q)&&q>=r&&(q-r)%P===0){isTie=true;if(q>tie[0])tie=[q,r,o.w,o.T,m,mw];}
}
counts[j]+=isBad;unique[j]+=isTie;
}
return {slopes,affine,gap,gapBranches,bad,tie,lastByBranch,exceptionCount:exceptions.size,winningMax,counts,unique,freqSize:freq.map(o=>Object.keys(o).length),most:freq.map(o=>Object.entries(o).sort((a,b)=>b[1]-a[1]).slice(0,6)),memo:memo.size};
})();
if (JSON.stringify(result.gapBranches) !== '[[130130,26026,11011,812,38,3003,12012],[30030,18018,3003,171,28,3003,6006]]' ||
    JSON.stringify(result.affine) !== '[[-234234,31031,1001,812,7,3003,12012],[-6006,18018,3003,171,3,3003,6006]]' ||
    String(result.slopes) !== '7,1' || String(result.tie) !== '0' ||
    result.exceptionCount !== 50) throw Error('scale separation mismatch');
```

## Connection ledger

- [Session 202 two-port tournament sectors](https://github.com/eliottcassidy2000/math/blob/main/session202/edge-order/PROOF.md) likewise keep internal states separate before an aggregate comparison. Here the states are residue rays, not path orders.
- [Lonely Runner sector ridge](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc14-wide-branch-sector-ridge-codex-s47.md) also separates the nearest competitor from the generic slope regime: the boundary representative can govern the sharp global margin.
- [Project 04 weighted flat law](https://github.com/eliottcassidy2000/math/blob/dde78be6ab90ac33bdd81e636a1e4968772a2197/research/project04-grouped-offset-custom-domain-weight-flat-law.md) is the decoder analogue: distinct states are assigned a distance only after their nuisance degrees of freedom have been handled. Here the nuisance coordinate is translation and the comparison is one-sided, not a metric.
