# Shared-prime contact versus shared-gap overlap: three parity thresholds

[The odd-first overlapping separator](https://github.com/eliottcassidy2000/math/blob/58f858591fb8c638104c600e8cccc9aef335bcff/research/gilbreath-hard-pair-overlapping-alternating-separator-cap99.md) first shares a gap at cap 99. Keep the same old words A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1), same common six append controls, and same sixth-output requirement. The complete comparison is:

| Probe parity | Minimum cap sharing at least one whole gap | Order; shift B−A; number of minimizing words | Minimum cap touching at exactly one site | Order; shift B−A; number of minimizing words |
|---|---:|---|---:|---|
| None | **27** | B first; −274; 15 | **22** | B first; −274; 3 |
| Even-first alternating | **50** | B first; −484; 4 | **22** | B first; −274; 1 |
| Odd-first alternating | **99** | A first; +776; 4 | **24** | B first; −274; 26 |

These are union-wheel admissibility minima with overlap consistency, not observed consecutive prime runs. The impossibility of B-first under the old odd-first shared-*gap* condition does not forbid B-first terminal contact, nor does it survive switching the parity phase.

* A minimum unrestricted overlap word is (26,24,21,27,27,1). B's full span is 276 and A begins at offset 274, so exactly the first gap of A is shared.
* A minimum even-first overlap word is (38,45,48,49,50,1). B's span is 486 and A begins at offset 484, again sharing just A's first gap.
* At terminal contact, (20,21,22,21,20,21) attains both unrestricted and even-first cap 22. The odd-first (15,18,21,24,23,24) attains cap 24. The earlier B span in both examples is 274, exactly the displacement of the later start.

## Why the small certificate is exhaustive

The sixth output separates iff the first common control is at least 5, by the [left-diagonal echo law](https://github.com/eliottcassidy2000/math/blob/256e29e7336ca885bf43a9d8c4bb49d4c028d016/research/gilbreath-hard-pair-four-literal-appends-and-six-output.md). If the later word starts at prime index s of the earlier word (0-based), then s≤6 would force that first common control to coincide with one of the later word's old half-gaps, all at most 3. Thus shared gaps only require s=7,…,11, and terminal contact is s=12. For s<12, the last 12−s controls are forced by the later word's old prefix. The parity restriction therefore also restricts the parity of s: odd-first shared-gap cases have s even, even-first cases have s odd. Allowing the one-gap s=11 phase is decisive.

With s fixed, choose residue vectors of the s−6 free entries independently modulo 3,5,7, retaining only joined tapes that pass the corresponding wheel. Combine by CRT and enforce parity if requested. Among controls at most 99 there cannot be two representatives of the same residue class modulo 105 (nor modulo 210 with parity), so every solution up to all three claimed minima occurs in this finite list. Apply the other wheels through 23, sufficient for at most 25 selected sites. Contact instead admits a small bounded direct search: prefix-prune each old-plus-partial word against its own wheels and test the joined full tape upon the sixth control. Since all contact thresholds are ≤24, that search certifies both bounds and counts. The replay verifies the signed displacement and number of optimal words, not only existence.

Any literal shared-gap or contact realization which separates at append six has shared at least five actual gaps and [cannot invoke a selected small prime to evade the union wheels](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md). Thus these admissibility minima are unconditional lower bounds on literal realizations. Conversely each displayed joined word has a conditional consecutive-prime realization by assigning distinct composite guards to unselected sites and invoking Dickson. Neither direction proves one exists unconditionally.

Archive comparisons: [Mondrian contact pinning](https://github.com/eliottcassidy2000/math/blob/9f792f66b2e72fc6f2f01d08fc4741e69be3abf3/research/mondrian-24-contact-pinning-one-positive-side.md) separates touching an endpoint from carrying data across an overlap; [Pollock phase doubling](https://github.com/eliottcassidy2000/math/blob/9f792f66b2e72fc6f2f01d08fc4741e69be3abf3/05-knowledge/results/pollock_phase_doubling_local_unwrapped_stability_20261210.md) keeps a chosen phase instead of forgetting it at reduction; [Chan–Pak branching shells](https://github.com/eliottcassidy2000/math/blob/9f792f66b2e72fc6f2f01d08fc4741e69be3abf3/05-knowledge/results/chanpak_branching_mills_shells_20261128/README.md) use a local compatibility gate before composing global objects. These are proof-design analogies, not reductions between conjectures.

## Replay

```js
const A=[1,2,1,2,3,1],B=[3,2,1,2,3,1],P=[3,5,7,11,13,17,19,23];
const good=(w,p)=>{if(w.length+1<p)return true;let j=0,S=1;for(const x of w){j=(j+x)%p;S|=1<<j;}return S!==(1<<p)-1;};
const join=(t,u,s,W)=>t.concat(W,u.concat(W).slice(12-s));
const res=(t,u,s,p)=>{let V=[];for(let m=0;m<p**(s-6);m++){let z=m;const w=Array.from({length:s-6},()=>{let x=z%p;z=(z/p)|0;return x;});if(good(join(t,u,s,w.concat(u.slice(0,12-s))),p))V.push(w);}return V;};
const modes=["any","even","odd"], make=()=>modes.map(()=>({cap:Infinity,words:[]}));
const track=(stats,i,W,d)=>{const c=Math.max(...W),z=stats[i];if(c>z.cap)return;if(c<z.cap){z.cap=c;z.words=[];}z.words.push([W,d]);};
const overlap=make(),touch=make();
for(const [t,u,sign] of [[A,B,1],[B,A,-1]])for(let s=7;s<=11;s++){
 const F=u.slice(0,12-s),[U,V,W]=[3,5,7].map(p=>res(t,u,s,p));
 for(const x of U)for(const y of V)for(const z of W)for(const [i,mode] of modes.entries()){
  const par=(v,j)=>i===0||v%2===(j+(i===2?1:0))%2;
  if(F.some((v,j)=>!par(v,s-6+j)))continue;
  const w=x.map((v,j)=>{let n=(70*v+21*y[j]+15*z[j])%105;while(n<(j===0?5:1)||!par(n,j))n+=105;return n;});
  const L=w.concat(F);
  if(Math.max(...L)<=Math.min(99,overlap[i].cap)&&P.slice(3).every(p=>good(join(t,u,s,L),p)))
   track(overlap,i,L,sign*2*t.concat(w).reduce((a,b)=>a+b,0));
 }
}
function go(w){
 if(w.length===6){
  for(const [t,u,s] of [[A,B,1],[B,A,-1]])if(P.every(p=>good(join(t,u,12,w),p)))
   for(const [i,mode] of modes.entries())if(i===0||w.every((v,j)=>v%2===(j+(i===2?1:0))%2))
    track(touch,i,w,s*2*t.concat(w).reduce((a,b)=>a+b,0));
  return;
 }
 for(let x=w.length?1:5;x<=24;x++){
  const v=[...w,x];
  if(P.every(p=>good(A.concat(v),p)&&good(B.concat(v),p)))go(v);
 }
}
go([]);
const compact=S=>S.map(x=>[x.cap,x.words.length,[...new Set(x.words.map(y=>y[1]))]]);
if(JSON.stringify(compact(overlap))!==JSON.stringify([[27,15,[-274]],[50,4,[-484]],[99,4,[776]]])||
 JSON.stringify(compact(touch))!==JSON.stringify([[22,3,[-274]],[22,1,[-274]],[24,26,[-274]]]))
 throw Error("threshold or count");
console.log({overlap:compact(overlap),touch:compact(touch)});

```
