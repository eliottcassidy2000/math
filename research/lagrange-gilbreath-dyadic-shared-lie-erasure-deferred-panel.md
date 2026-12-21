# A shared erasure costs one extra read across any number of dyadic phase panels

Let h=2^k≥4. In each of N independent panels, the unknown is a full even-parity h-phase word. The panel provides h systematic phase reports and a distance-four address bank of k+1 distinct later physical reports: the h phase addresses in those later reports have pairwise distance at least two. Reports are local to a panel. Across the entire run at most one report is wrong and at most one other report is erased with its location announced. Counts include erased attempts. There are no physical rereads.

**Exact adaptive cost: hN+k+1. Exact fixed cost: (h+k+1)N.** This holds for arbitrary interleaving in the adaptive lower bound. In particular the actual depth-25 prime fibre gives **8N+4 adaptive versus 12N fixed**. These are independently chosen prime blocks, not one longer consecutive block. The theorem is about report parity, not prime magnitudes.

The source-first connections are the [exact-versus-noisy-trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md), [Erdős's one-lie direct product](https://github.com/eliottcassidy2000/math/blob/6cd86133224983107ada1f1f2b56733e15ec958e/research/erdos-gilbreath-raw-seam-shared-lie-direct-product.md), and [Hadamard's dyadic Gray bank](https://github.com/eliottcassidy2000/math/blob/6100b49fff1bb96a4c081a7c370593ca7b806dd7/research/hadamard-gilbreath-gray-phase-lie-erasure.md). The [actual eight-phase bank](https://github.com/eliottcassidy2000/math/blob/e90d4b1e36c78769177a62552e705c06f47db194/research/nemenyi-gilbreath-depth25-twelve-read-erasure-repair.md) uses depth 25 positions 0–7 and (28,0),(28,2),(30,1),(31,0). At h=4 the formula agrees with [Neményi's stronger two-row version](https://github.com/eliottcassidy2000/math/blob/fa31124ca61517316e0d82fce8c68f33fe3a08ac/research/nemenyi-gilbreath-shared-lie-erasure-product-two-rows.md), which finds fresh substitutes and avoids the third row. Here the new mechanism needs no duplicate report for an erased base bit.

## Upper bound: defer, rather than replace, the first erased panel

Process intact panels by reading all h systematic bits. If their parity agrees, the panel is certified, because only one wrong bit is allowed. If it disagrees, the lie definitely occurred inside those h reads. Each phase gives a different syndrome in the later bank, still distinct after deleting any one later check. Thus k successful later reports identify and correct the wrong systematic phase, using at most k+1 attempts if an erasure occurs there. After localizing the lie, any fresh panel can be finished noiselessly in h−1 successful systematic reports; an erasure there costs at most one extra attempt, even if that panel has no repeated physical form.

The remaining case is a systematic erasure *before* the lie is located. Suspend that panel immediately, keeping the previous successful systematic reads. Process the other panels as above.

- If they all pass, return to the suspended panel and complete its nominated bank. There are h+k+1 total attempts in that panel, including its already-erased report. Distance four corrects the mixed faults, and every other panel used h attempts.
- If another panel fails, the lie is localized there. The suspended panel's successful reports were all correct; complete it to h−1 successful systematic reports from the h−1 nonerased cells. Including the erased attempt, that costs at most h there. The failing panel costs h+k since the erasure is already spent. Unstarted panels now cost h−1.

The bounds cover no-fault and one-fault runs too. The key is that an erased panel does not need a clean certificate while the lie could still be there, provided we return only after global localization or finish its full distance-four bank.

## Lower bounds

Erase the first attempt of any policy. Its reply contains no information, so what remains is the one-lie product problem, even if the menu is enlarged back to its unerased version and extra local linear probes are allowed. A single h-phase panel has d=h−1 free bits and one-lie complexity at least h+k: for q=h+k−1, the counting bound 2^(h−1)(q+1)≤2^q would require h+k≤h. Erdős's last-pivotal-event product bound therefore forces at least (N−1)h+h+k more reads. Together with the erased attempt this gives the claimed adaptive bound. This lower bound is unaffected by alternate physical copies, provided there are no cross-panel queries.

A fixed bank must already handle both faults confined to any chosen panel while all other panels are held fixed. The single-panel lower bound is h+k+1, and the given distance-four bank attains it independently in every panel.

## Replay

The binary masks below implement the nominated physical banks; the held-open panel is returned to only in the two cases of the proof. The h=4 replay exhausts the three-panel product and every possible pair of fault attempt indices. The h=8 replay exercises a bounded subset of the two-panel product; the upper and lower proofs are not computational.

```js
const parity=n=>{let b=0;for(;n;n&=n-1)b^=1;return b};
function run(S,h,C,lie,erase){
 const k=C.length-1,B=Array.from({length:h},(_,j)=>1<<j), A=S.map(()=>new Map), out=[];
 let n=0,spent=false,park=-1;
 function read(i,m){if(A[i].has(m))throw Error("reread");n++;
  const b=n===erase?null:parity(S[i]&m)^+(n===lie);A[i].set(m,b);return b}
 function decode(i,e){
  const cand=[];
  for(let x=0;x<1<<h;x++)if(!parity(x)){
   let d=0;for(const [m,b] of A[i])if(b!==null&&b!==parity(x&m))d++;
   if(d<=e)cand.push(x);
  }
  if(cand.length!==1)throw Error("ambiguous");out[i]=cand[0];
 }
 function noiseless(i){let j=[...A[i].values()].filter(x=>x!==null).length;
  for(const m of B)if(j<h-1&&!A[i].has(m)&&read(i,m)!==null)j++;
  decode(i,0)
 }
 for(let i=0;i<S.length;i++){
  if(spent){noiseless(i);continue}
  let v=0;for(const m of B){const a=read(i,m);if(a===null){park=i;break}v^=a}
  if(park===i)continue;
  if(!v)decode(i,0);
  else{
   spent=true;let j=0;for(const m of C)if(read(i,m)!==null&&++j===k)break;
   decode(i,1);if(park>=0){noiseless(park);park=-1}
  }
 }
 if(park>=0){for(const m of [...B,...C])if(!A[park].has(m))read(park,m);decode(park,1)}
 if(S.some((x,i)=>out[i]!==x)||n>S.length*h+k+1)throw Error("decoder");
 return n;
}
const four=Array.from({length:16},(_,x)=>x).filter(x=>!parity(x));
for(const [h,C,N,words] of [[4,[3,6,5],3,four],[8,[15,60,102,85],2,[0,3,85,255]]]){
 const B=N*h+C.length;let max=0,tests=0;
 for(const a of words)for(const b of words)for(const c of (N===3?words:[0]))
  for(let l=0;l<=B;l++)for(let e=0;e<=B;e++)if(!l||l!==e){
   max=Math.max(max,run(N===3?[a,b,c]:[a,b],h,C,l,e));tests++;
  }
 if(max!==B)throw Error("worst case");
 console.log({h,N,max,tests});
}
```
