# The 18-return window bits form one physical cube with fixed phases

The [18-return window-loss calculation](https://github.com/eliottcassidy2000/math/blob/946af243699e7a71906a5e8a76455c873535ff16/research/gilbreath-hub-window-loss-transversals-and-eighteen-return.md) distinguishes the two 17-return windows. The [six-test classification](https://github.com/eliottcassidy2000/math/blob/2ab5d6f544f3e542a6146f397d9c035cd153c94a/research/gilbreath-depth18-window-loss-complementary-edges-and-free-cube.md) exhibits all eight possible signatures. A stronger fact is that one fixed physical tape and three independent single-block switches realize the entire cube **without changing any prime's chosen phase in the 18-return bank**.

Start with zero-based word IDs (2,96,37,12,24,72,17,0,23,79,12,72,6,12,0,6,72,0). Initially all three nonforced tests pass. The switches shut off just the indicated test; return and block columns are one-based, alternatives zero-based.

| Return | Choice block | Alternative change | Test switched off |
|---:|---:|:---:|:---|
| 11 | 1 | 0 → 1 | prefix 677 |
| 3 | 1 | 1 → 0 | suffix 541 |
| 14 | 5 | 0 → 2 | suffix 593 |

Every relevant prime has a phase box containing the anchor and **both alternatives at all three marked coordinates**. The phase can therefore be fixed before any of the switches is chosen. Equivalently, the union of the physical endpoint sets of the eight corners omits a residue at each prime in the individually 18-permissive bank. The CRT combines these fixed phases for any finite sub-bank. This does not assert that the union is admissible at primes omitted from the bank or that any corner occurs as a run of primes.

This distinction is stronger than obtaining eight witnesses with separate local phases: the proof gives independent physical switches rather than only a surjective display. It is the fixed-phase counterpart of the [local edit versus global read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md).

## Replay

Run after `prep` and `boxes` in the pinned window-loss replay. A phase box is a product of masks, so the two allowed alternatives at each switch suffice; there is no hidden compatibility test on pairs of switch settings.

```js
const base = [2,96,37,12,24,72,17,0,23,79,12,72,6,12,0,6,72,0];
const anchor = base.flatMap(w=>{
 const a=[];for(let i=4;i>=0;i--){a[i]=w%D[i];w=Math.floor(w/D[i]);}
 return a;
});
const edits=[[50,1],[10,0],[69,2]],P=[];
for(let p=2;p<=3241;p++)if(P.every(q=>p%q))P.push(p);
let n=0;
const accepts=(b,w)=>b.every((x,i)=>x&(1<<w[i]));
for(const p of P.filter(p=>p>13)){
 const data=prep(p);
 if(data.max<18)continue;
 n++;
 if(!boxes(data,18).some(([,b])=>accepts(b,anchor)&&edits.every(([i,c])=>b[i]&(1<<c))))throw Error("phase must be shared");
}
if(n!==355)throw Error("bank");
const tests=[0,1].flatMap(s=>[541,593,677].map(p=>[s,boxes(prep(p),17)]));
const signs=[];
for(let t=0;t<8;t++){
 const w=anchor.slice();
 edits.forEach(([i,c],j)=>{if(t&(1<<j))w[i]=c;});
 signs.push(tests.reduce((n,[s,B],j)=>B.some(([,b])=>accepts(b,w.slice(5*s,5*s+85)))?n|(1<<j):n,0));
}
if(signs.join()!=="28,24,20,16,12,8,4,0")throw Error("window signature");
```
