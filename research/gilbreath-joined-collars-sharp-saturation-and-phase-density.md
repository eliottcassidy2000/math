# Joined collars: sharp saturation boundary and phase-density asymptotic

[Euler's joined-collar construction](https://github.com/eliottcassidy2000/math/blob/3797fac23b8a73c17964214f08aa944cf16b70ab/research/gilbreath-joined-collars-eventual-robust-primorial-laws.md) attains the capacity lower bound for redundancy R≥4. Here **four is sharp** for both joins, and the ratio of their optimal-bank phase counts tends to **922640625/1624**. Their density ratio nevertheless tends to zero, even conditioning on endpoint survival.

Each carrier has 30 remaining holes after fixing the mod-6 phase: A→B at shift 228 and B→A at shift 192. The capacity bounds on the number of free primes are 30R−47 and 30R−44. Equality requires every multi-hit prime to be used at a legal maximum and every hole to receive exactly R factors.

## Four is the first saturation

At R=2 the lower bounds 13 and 16 are smaller than the numbers of multi-hit primes, 28 and 27. At R=3 there are short independent obstructions:

- A→B: consider only holes 244,256,268,286. A maximum strike at prime 5 hits at least two of them. Each of 7,11,13,17,19,29,61,67,89,101,107 hits at least one. Thirteen forced incidences do not fit twelve slots.
- B→A: consider only 58,198,250. The maxima at 5 and 13 hit two each; 7,23,61,73,79 hit at least one each. The nine slots are full, so 7 must choose its only maximum phase that hits just one of these sites, namely 250. But 13,23,61 also hit 250. The fourth strike is forced.

The replay gives independent R=4 witnesses for all primes through 139. Above 147 every prime may strike any chosen hole and only that marked site: the largest gap involving a hole is at most 294 and all marked offsets are even. Assign these remaining primes to fill the deficits, then use 30 new primes for each increment of R. The obstructions show failure of the capacity bound, not the exact minima at R=2 or R=3.

## Counting and density

For the common small bank (the 32 free primes through 139), the maximum strike totals are K_A=79 and K_B=76. The choice counts for those maximum phases, before testing per-hole deficits, are U_A=9720200618311680 and U_B=204530468290560000. For each joint maximum assignment α let d_h(α) be the count at hole h. The [deficit-polynomial law](https://github.com/eliottcassidy2000/math/blob/3f4176633db0f3860cdc9e9389e68548a478fe97/research/gilbreath-robust-cover-phase-polynomials-and-density-reversal.md) gives
`
 C_X(R) = (30R−K_X)! / (R!)^30 × sum_α product_h (R)_(d_h(α))
`
for R≥4, with (R)_(d)=0 for d>R. This simply assigns the distinct tail primes to the deficits. The polynomial has degree K_X and leading coefficient U_X. Hence the count ratio tends to 30³ U_B/U_A=922640625/1624. The B bank includes three additional primes. Dividing by their product gives the density ratio, which tends to zero. When conditioned on endpoint survival the extra factors are instead q−18, since the 18 endpoint offsets are distinct modulo every sufficiently large prime; multiplication by the fixed small-bank survival ratio does not change the limit. We do not claim monotonicity or a pointwise density inequality.

These are composite-hole residue certificates, not consecutive-prime realizations.

```js
function make(w){let E=[0,4];for(const x of w)E.push(E.at(-1)+6*+x);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)}}
const A=make("1212221"),B=make("1222121");
function join(X,Y,d){return [X.E.concat(Y.E.map(x=>x+d)),X.H.concat(Y.H.map(x=>x+d))]}

const proof=[[[5,1],[13,8],[17,14],[19,16],[23,12],[67,18],[89,66],[137,12],[7,2],[131,6],[139,16],[127,34],[11,2],[29,24],[61,12],[97,46],[53,34],[59,34],[103,46],[109,58],[47,6],[101,42],[107,42],[113,42],[31,17],[43,6],[41,12],[37,18],[83,18],[79,18],[73,24],[71,24]],[[5,3],[13,3],[19,18],[23,20],[59,16],[61,6],[71,66],[73,58],[7,5],[83,60],[113,12],[11,6],[43,11],[79,40],[89,48],[101,36],[107,24],[17,8],[53,16],[103,16],[109,28],[47,28],[97,40],[41,6],[29,7],[37,6],[31,12],[127,12],[67,18],[131,18],[137,24],[139,24]]];
const P=[];for(let p=2;p<=147;p++)if(!P.some(q=>p%q===0))P.push(p);
const C=[join(A,B,228),join(B,A,192)];
C.forEach(([E,H],i)=>{
 const G={};for(const p of P.slice(2)){let V=new Map;for(const h of H)if(!E.some(e=>e%p===h%p)){
   if(!V.has(h%p))V.set(h%p,[]);V.get(h%p).push(h);}
   let k=Math.max(...Array.from(V.values(),a=>a.length));G[p]=[...V].filter(([r,v])=>v.length===k);}
 let tot=0,mult=0,U=1n;for(const V of Object.values(G)){const k=V[0][1].length;tot+=k;mult+=+(k>1);U*=BigInt(V.length);}
 if(tot!==[79,76][i]||mult!==[28,27][i]||String(U)!==["9720200618311680","204530468290560000"][i])throw Error([tot,mult,String(U)]);
 const W=proof[i].sort((a,b)=>a[0]-b[0]);
 if(String(W.map(x=>x[0]))!==String(P.slice(2))||W.some(([p,r])=>!G[p].some(([a])=>a===r))||H.some(h=>W.filter(([p,r])=>h%p===r).length>4))throw Error("witness");
 const Q=i?[5,7,13,23,61,73,79]:[5,7,11,13,17,19,29,61,67,89,101,107],S=i?[58,198,250]:[244,256,268,286];
 function core(j,d){if(j===Q.length)return true;return G[Q[j]].some(([r,V])=>{let a=d.map((x,k)=>x+ +(V.includes(S[k])));return a.every(y=>y<=3)&&core(j+1,a);});}
 if(core(0,S.map(()=>0)))throw Error("core");
});
```
