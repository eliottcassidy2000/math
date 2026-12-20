# Translation changes the exact feedback budget on consecutive primes

[Euclid's four-gap chart](https://github.com/eliottcassidy2000/abstract-structures/blob/6e001e7a807663023f62502e30365d05a3b9d2a8/abstract-concepts/gilbreath-cap-three-feedback-reading-threshold.md#actual-consecutive-primes-three-reads-versus-four) uses consecutive primes above five with half-gaps h_i=a+(i mod 2)+2u_i for i=0,1,2,3, at a=3. Its apex needs three adaptive or four fixed entrance reads. Translations preserve the third-difference apex as a function of the four bits, but they do not preserve which bit patterns occur on consecutive primes.

At a=9 all eleven wheel-allowed masks occur at actual consecutive primes and the same three-versus-four advantage survives. At both a=6 and a=12 all twelve wheel-allowed masks occur, and adaptive and fixed each need four reads. In particular this recovers, with a rigorous witness, the twelfth chart mask at a=12: decimal mask 11 has consecutive primes beginning at 27,389,911 at offsets (0,28,58,82,112).

## The exact wheel dictionary

Use mask x=Σ2^i u_i. The five prime offsets are 0 followed by cumulative sums of 2h_i. Any realized pattern must omit a residue in each of the mod-3 and mod-5 wheels. For the modularly allowed domain the entire classification, periodic in a modulo 15, is:

| a mod 15 | Masks allowed | Fixed / adaptive reads |
|---|---:|---:|
| a not divisible by 3 | 5 | 0 / 0 |
| 3 or 9 | 11 | 4 / 3 |
| 0, 6 or 12 | 12 | 4 / 4 |

When 3 divides a, the mod-3 wheel leaves the same twelve masks: 2,3,4,5,6,8,9,10,11,12,13,14. The mod-5 wheel deletes exactly mask 2 at a≡3 or mask 11 at a≡9; no other deletion occurs on that twelve-mask domain. Either single deletion is enough for feedback to save a read. This is a finite analogue of a seam with one omitted entry: the apex map stays put, and the wheel, not a different apex rule, creates the saving. When 3 does not divide a, the mod-3 wheel alone forces zero apex. No assertion of realization of every wheel mask at every translation is made.

The full primeness/consecutiveness checks for a=6,9,12 are below (all intervening integers are tested). The fixed-bank proof checks whether two allowed patterns agreeing on the queried coordinates can have different apex values. The adaptive proof uses the exact minimax recurrence: return zero on a constant target fiber, otherwise minimize over a queried coordinate one plus the maximum of the two subfiber costs. Only sixteen masks are involved. Thus the budgets for these three translations are exact on the entire specified actual-prime domain, not just on a bounded sample. This is interior; it does not prove a bound on prime gaps or the anchored prime-2 wall.

```js
const h=(a,x)=>Array.from({length:4},(_,i)=>a+(i&1)+2*(x>>i&1));
function offsets(a,x){let s=0;return [0,...h(a,x).map(v=>s+=2*v)];}
const wheel=(a,x,ps=[3,5])=>ps.every(p=>new Set(offsets(a,x).map(z=>z%p)).size<p);
function target(x){let v=h(1,x);while(v.length>1)v=v.slice(1).map((z,i)=>Math.abs(v[i]-z));return v[0]/2;}
function costs(xs){
 const pure=m=>m.length<2||m.every(x=>target(x)===target(m[0]));
 const dt=(ys,free=15)=>pure(ys)?0:1+Math.min(...[0,1,2,3].filter(i=>free>>i&1).map(i=>Math.max(dt(ys.filter(x=>x>>i&1),free^(1<<i)),dt(ys.filter(x=>!(x>>i&1)),free^(1<<i)))));
 const fixed=[];for(let t=0;t<16;t++)if(xs.every(x=>xs.every(y=>((x^y)&t)||target(x)===target(y))))fixed.push(t.toString(2).replace(/0/g,"").length);
 return [Math.min(...fixed),dt(xs)];
}
const out=Array.from({length:15},(_,i)=>{const a=i+1;const xs=Array.from({length:16},(_,x)=>x).filter(x=>wheel(a,x));return [a,xs.length,...costs(xs)];});
const witnesses={
 6:{4:14657,2:48341,3:50707,13:56827,10:118831,12:249737,8:327251,5:329473,9:364627,6:1218571,11:1594387,14:2075917},
 9:{8:534473,9:707299,14:1137439,4:1439909,6:2039179,2:2841851,5:4484569,3:5142967,12:5188679,10:6552919,13:9653599},
 12:{3:1706869,8:2927867,10:4598623,14:5082409,2:9563039,5:11399989,12:11668049,4:14778809,6:17332969,13:20014639,9:23928859,11:27389911}
};
function prime(n){
 if(n<2||n%2===0)return n===2;
 for(let k=3;k*k<=n;k+=2)if(n%k===0)return false;
 return true;
}
for(const [A,ws] of Object.entries(witnesses)){
 const a=+A,xs=Object.keys(ws).map(Number);
 if(xs.length!==out[a-1][1])throw Error("incomplete");
 for(const x of xs){
  if(!wheel(a,x))throw Error("wheel");
  const o=offsets(a,x),p=ws[x];
  for(let j=0;j<=o[4];j++)if(prime(p+j)!==o.includes(j))throw Error([a,x,p,j]);
 }
}
if(String(out.slice(0,15).map(x=>x.slice(1).join("/")))!=="5/0/0,5/0/0,11/4/3,5/0/0,5/0/0,12/4/4,5/0/0,5/0/0,11/4/3,5/0/0,5/0/0,12/4/4,5/0/0,5/0/0,12/4/4")throw Error(out);

```
