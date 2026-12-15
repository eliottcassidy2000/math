# Repeated wheel-prime scaling is a constraint release

Write F(s) for the minimum wheel-admissible span of the mod-five width-thirteen tent and P=15015 for the odd wheel modulus. The [first-scaling law](https://github.com/eliottcassidy2000/math/blob/44ff6ab1d02673999894daf7936aa3b105f69923/research/gilbreath-tent-wheel-prime-scaling-law.md) says that F(13s)=13F(s) if 13 does not divide s. In contrast, **F(13s)<13F(s) at every scale already divisible by 13**. The loss is at least 8112, attained at s=52, and can be as large as 4684680. The same strictness holds at repeated 5, 7 and 11 but not at repeated 3.

## Exact wheel release and a universal sharp bound

Let F_{-p}(s) minimize with the p-wheel omitted. If p already divides s, then **F(ps)=p F_{-p}(s)**: at scale ps, admissibility at p is precisely m=0 mod p. Substituting m=p u makes every cumulative offset exactly p times its value at scale s and translation u. This preserves the other wheel tests in both directions. The same proof works for squarefree k composed of wheel primes already dividing s: F(ks)=k F_{-k}(s), dropping those primes.

Let Q=P/p. Given an optimum for F_{-p}(s), its translation u can be replaced by u+jQ without disturbing the other wheels. One j in [0,p-1] makes this a multiple of p. Thus
```
0 <= p F(s)-F(ps) <= 26(p-1)P    (p divides s).
```
This bound is sharp simultaneously for all p at every positive multiple of P, because the minimum translation is then P at both scales and the minimum shape sum is constant. Iteration gives the sharp joint bound `0 <= kF(s)-F(ks) <= 26(k-1)P` for any k supported on wheel primes already dividing s, including prime powers: the individual bounds telescope. The identity with the dropped wheels is claimed only for squarefree k.

## Exact lower floors and finite replay

| p already dividing s | Minimum of pF(s)-F(ps) | First attaining s | Maximum |
|---|---:|---:|---:|
| 3 | 0 | 87 | 780780 |
| 5 | 1170 | 30 | 1561560 |
| 7 | 2730 | 28 | 2342340 |
| 11 | 4290 | 649 | 3903900 |
| 13 | 8112 | 52 | 4684680 |

Above s=16016, both s and ps use the same eventual shape when p divides s. Therefore the slope cancels, and each row is checked by just the first stabilized s in each residue modulo P. At smaller s, the [nine-shape basis](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md) suffices for both sides. The replay also computes the first-multiplication phase; for 3 not dividing s it subtracts 36s to isolate the periodic tail.

```js
const rows = (()=>{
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
const W=[87,155,808,936,83,171,211,812,170];
const read=(w,s)=>{let [a,b,c,d,e]=ps.map(p=>s%p),t=ws[w].tab;return get(t[0][a],t[1][b],t[2][c],t[3][d],t[4][e]);};
function opt(s,force=false){let out=[Infinity,null,null];for(const w of force?[s%3?87:155]:W){const m=read(w,s),f=2*s*ws[w].T+26*m;if(f<out[0])out=[f,w,m];}return out;}
let summary=[];
for(const p of ps){
let tab=[], res=[];
for(let s=1;s<=P;s++){let S=s+P*Math.ceil((16017-s)/P),a=opt(S,true),b=opt(p*S,true);tab[s-1]=p*a[0]-b[0]-(p===3&&s%3?36*S:0);}
for(const branch of [0,1]){
const t=tab.filter((_,i)=>Number((i+1)%p===0)===branch);
const max=Math.max(...t),min=Math.min(...t);
const maxR=tab.map((v,i)=>v===max&&Number((i+1)%p===0)===branch?i+1:0).filter(Boolean);
const count=t.filter(x=>x!==0).length;
const period=P/ps.filter(q=>q!==p&&tab.every((v,i)=>Number((i+1)%p===0)!==branch||v===tab[(i+P/q)%P])).reduce((a,b)=>a*b,1);
let allMin=[min,tab.findIndex((v,i)=>v===min&&Number((i+1)%p===0)===branch)+1];allMin[1]+=P*Math.ceil((16017-allMin[1])/P);let anomalies=[], allMax=[max,maxR[0]+P*Math.ceil((16017-maxR[0])/P)];
for(let s=1;s<16017;s++)if(Number(s%p===0)===branch){
const D=p*opt(s)[0]-opt(p*s)[0]-(p===3&&s%3?36*s:0);
if(D<allMin[0] || (D===allMin[0]&&s<allMin[1]))allMin=[D,s];if(D!==tab[(s-1)%P]) anomalies.push(s);
if(D>allMax[0] || (D===allMax[0]&&s<allMax[1]))allMax=[D,s];
}
res.push({branch,min,max,maxR:maxR.slice(0,8),count,period,anomalies:anomalies.length,last:anomalies.at(-1),allMax,allMin});
}
summary.push([p,res]);
}
return summary;})();
const repeated = rows.map(([p,[_,r]])=>[p,r.allMin[0],r.allMin[1],r.allMax[0]]);
if (JSON.stringify(repeated)!=='[[3,0,87,780780],[5,1170,30,1561560],[7,2730,28,2342340],[11,4290,649,3903900],[13,8112,52,4684680]]')
  throw Error('wheel release census mismatch');
```

The structural point is that rescaling a visible shape can *remove* a constraint rather than transport it. The [Tate digit transfer](https://github.com/eliottcassidy2000/math/blob/896a066682307bef8a94ff9d77d971ba0f4315be/05-knowledge/results/tate_norm_digit_integral_transfer_20261209.md) likewise separates common scale from primitive shape; the [scalar Kummer nonentry](https://github.com/eliottcassidy2000/math/blob/896a066682307bef8a94ff9d77d971ba0f4315be/01-canon/theorems/THM-3724-y0-w004-scalar-13-kummer-twist-nonentry.md) keeps the obstruction as a separate coordinate; the [Project 04 weighted flats](https://github.com/eliottcassidy2000/math/blob/dde78be6ab90ac33bdd81e636a1e4968772a2197/research/project04-grouped-offset-custom-domain-weight-flat-law.md) distinguish preserving projected data from preserving its compatible lifts. These are archive analogies, not identifications. In particular, the scale law acts on admissible profiles, not on consecutive primes.
