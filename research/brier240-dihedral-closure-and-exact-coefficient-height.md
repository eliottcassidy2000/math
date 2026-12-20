# Signed dihedral arithmetic orbits of the minimal Brier repairs

Combine [Euler's six erasure masks](./euler-brier240-joint-erasure-six-masks.md) with [Gauss's one-rephase 18-guard result](./gauss-brier240-one-rephase-eighteen.md). Keep the same prime labels and orders, but now permit a common phase displacement, a common phase reversal, and exchange of plus and minus.

## One clock, three operations

Let (Q) be the odd product of guard primes. The marked coefficient is a unit (k\bmod Q). Every operation
[
 k\longmapsto \epsilon 2^t k^\sigma\pmod Q,\qquad
 \epsilon,\sigma\in\{+1,-1\},\quad t\in\mathbb Z/240
]
preserves the complete two-sign coverage. The odd positive residue is then taken modulo (2Q). If a guard originally hits at exponent (a), its new hit is at (sigma a-t); the sign is exchanged exactly when (epsilon=-1). The exponent order is precisely 240 in these families, including the 18-guard one (lcm of 16, 48, 40, 120).

The action has 960 elements: a dihedral clock of order 480 times independent sign exchange. It acts freely on each of the displayed coefficients. Indeed, the unchanged odd-order guard 7 rules out global sign exchange in any transformation between fixed templates. Inversion would require (t\equiv -2a\bmod d) on each unchanged odd-order plus guard: at 31, (t\equiv1\bmod5); at 151, (t\equiv12\bmod15), incompatible. With no reversal, preserving all unchanged old placements requires (t=0\bmod120); the 48-order guards distinguish (t=120) from zero. The half-turn pairs distinct templates, in both the 19- and 18-guard sets, and no other action connects two templates.

## Exact results

| Starting chart | Fixed placements | Distinct arithmetic orbits | Distinct coefficient classes after closure |
|---|---:|---:|---:|
| Frozen old phases, 19 guards | 24 | 12 | 11,520 |
| One old phase changed, 18 guards | 4 | 2 | 1,920 |

The six joint-erasure masks of the frozen 19-guard chart fall into **three** dihedral shape classes (each has eight starting assignments); two of size 26 and one of size 24. All three have trivial stabilizers, so each supports 480 distinct shifted/reversed incidence masks. Thus matching the bare erasure size does not identify its geometry.

Minimum positive odd coefficient over the 19-guard closure:
```
1820714629326477449985006999369482359159033268681333
mod 81420286716504233181663290937363683460661484001683589570
```
The optimum retains the order-80 prime and has 26 jointly protected phases. Marginal double-cover counts 122,76 after the new sign exchange. Its exact guard hits (prime, order, minus, plus) are
```
[[3,2,1,0],[7,3,2,null],[5,4,1,3],[31,5,0,null],[17,8,1,5],[11,10,2,7],[13,12,10,4],[151,15,3,null],[41,20,4,14],[241,24,5,17],[331,30,6,21],[61,60,16,46],[1321,60,28,58],[4562284561,120,54,114],[257,16,9,1],[97,48,1,25],[673,48,33,9],[4278255361,80,74,34],[394783681,240,114,234]]
```
The minimum in the 24-protected subfamily is 521797115598436910916775656241802989085180972023865509.

In the smaller, 18-guard closure the minimum is
```
585349781631944012131296666267532362517
mod 2973432870367815856860212156860722902606370
```
It is obtained from Gauss's second representative by inversion followed by multiplication by (2^{224}). All these moduli and coefficients are exact integers; the two minimum coefficients exceed their largest guard prime. Hence they are Brier numbers, not only formal coverage masks. These are minima in the indicated finite closures, not global Brier or Riesel minima.

## Transfer dictionary

* [A06 coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a common action preserves every local hit, but minimizing integer height requires CRT in one common frame. Selecting a locally smallest residue independently is not a global height calculation.
* The marked cycle of the degree-two Moore/Paley construction: reversal and translation generate the clock symmetry, but the guard labels distinguish reversal from merely rotating the incidence polygon.
* The torus-cut picture of [CRT rectangularizations](./riesel-24-crt-rectangularizations-torus-slicing.md): changing the cut preserves covering but changes the positive representative. The 120 half-turn accounts exactly for the double counting.

## Exact finite replay

```js
const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const fresh=[[4278255361,80],[394783681,240],[46908728641,240]];
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let a=m,b=mod(x,m),u=0n,v=1n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error("not unit");return mod(u,m)}
function crt(R){let k=1n,M=2n; for(const [p,d,a,b] of R){const P=BigInt(p), v=a===null?-inv(2n**BigInt(b),P):inv(2n**BigInt(a),P);k+=M*mod((v-k)*inv(M,P),P);M*=P}return [k,M]}
let records=new Map(),shapes=new Map(),best={}; let fixed=0n;
for(const [dyadic,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(const [p,q] of [[78,198],[198,78]]){
 const R=old.concat([[257,16,dyadic,(dyadic+8)%16],[97,48,u,(u+24)%48],[673,48,v,(v+24)%48],
 ...[[i,p],[j,q]].map(([k,e])=>{let [P,d]=fresh[k];return [P,d,(e+d/2)%d,e%d]})]);
 const J=[];for(let x=0;x<240;x++){let t=[2,3].map(s=>R.filter(r=>r[s]===x%r[1]).length);if(t.some(y=>!y))throw Error("uncovered");if(t.every(y=>y>=2))J.push(x)}
 let sh=null,stab=0;for(let s of [1,-1])for(let t=0;t<240;t++){let z=J.map(x=>(s*x+t+240)%240).sort((a,b)=>a-b).join(",");if(z===J.join(","))stab++;if(sh===null||z<sh)sh=z}if(stab!==1)throw Error("stabilizer");shapes.set(sh,1+(shapes.get(sh)||0));
 const [k,M]=crt(R),m=M/2n;if(fixed===0n||k<fixed)fixed=k;
 for(let e=0;e<2;e++)for(let s of [1n,-1n]){let x=mod(s*(e?inv(k,m):k),m);for(let t=0;t<240;t++){let r=x%2n?x:x+m;let key=r+","+M;records.set(key,1+(records.get(key)||0));if(!best[J.length]||r<best[J.length].r)best[J.length]={r,M,k,e,s,t,R};x=x*2n%m;}}
}
if(records.size!==11520||[...records.values()].some(x=>x!==2)||shapes.size!==3||[...shapes.values()].some(x=>x!==8))throw Error("census");
if(best[26].r!==1820714629326477449985006999369482359159033268681333n||
best[24].r!==521797115598436910916775656241802989085180972023865509n)throw Error("minimum");

const M18=2973432870367815856860212156860722902606370n,m18=M18/2n;
const K18=[197474480954973193226374207403259504324313n,274450960342874861370148943468801112225613n,1568154185942842510643511910097034568826773n,1645130665330744178787286646162576176728073n];
let S18=new Map(),best18=M18;
for(const k of K18)for(let e=0;e<2;e++)for(const s of [1n,-1n]){
 let x=mod(s*(e?inv(k,m18):k),m18);
 for(let t=0;t<240;t++){let r=x%2n?x:x+m18;S18.set(String(r),1+(S18.get(String(r))||0));if(r<best18)best18=r;x=x*2n%m18;}
}
if(S18.size!==1920||[...S18.values()].some(x=>x!==2)||best18!==585349781631944012131296666267532362517n)throw Error("18-guard closure");
```
