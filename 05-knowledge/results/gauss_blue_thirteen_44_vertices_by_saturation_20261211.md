# Forty-four physical vertices by combining the mark and cubic bounds

2026-12-11. An independent witness and a short proof of the same 44-vertex optimum [Riemann found by direct guarded census](https://github.com/eliottcassidy2000/math/commit/a8f2e6a40dc53ed1afacc6cfcff48ef2bf163025). The shortcut is that a 42-vertex board would itself give a forbidden simple cubic reader. Scope: connected clean all-equality triangle/mirror realization, optional nonchording links, and the optimal thirteen-read rank-five affine profile.

## Lower bound without a new subdivision census

By [Euclid's 14-mark theorem](https://github.com/eliottcassidy2000/math/commit/45b77c17c001d45a2fc7b21544588ab0192a354d), there are at least 14 used marks. Each mark needs three mirror-pair slots; a physical mirror pair fills at most two slots, so the number of physical vertices is at least three times the number of active marks and is even. Below 44, we must have precisely 14 marks and exactly 42 physical vertices, with all slots shared among those marks. Any formally unused additional marks cannot participate: there are no slots left on a physical pair.

The used support is connected, simple, subcubic, and has no bridge, because every edge occurs on a chosen circuit. No pair of its degree-two marks can be adjacent. Otherwise remove one of them and replace its two edges by a direct edge between the old neighbors. This creates no parallel edge: a triangle containing two adjacent degree-two vertices would either be the entire support (impossible at rank five) or be attached to the rest by one bridge. Every chosen read that uses either degree-two vertex uses both; thus the replacement preserves inducedness. On the cycle space it is an isomorphism, so the affine chart and its thirteen retained words survive with only 13 marks, contrary to Euclid.

In the putative saturated 42-vertex ledger, spare slots must be paired among the degree-two marks. Since they are pairwise nonadjacent in the used graph, adding these links makes a *simple* cubic interaction graph on 14 marks. Its chosen reads are still induced, by the physical admissibility rule on the optional links. But [Kaczynski's independent cubic exclusion](https://github.com/eliottcassidy2000/math/commit/ace5f605793f6e72cfcad21c031634a8f4e92d23) excludes every simple connected cubic host of order 14. That contradiction proves the lower bound. In particular, allowing a repeated mirror-pair on an already required link, when permitted by the model, cannot rescue a 42-vertex realization.

## Independent 44-vertex witness

Start from the 18 used links below. The two optional links do not create any chord; they fill four spare slots. There are 20 shared pairs and two unshared pairs, for a total of 22 pairs or 44 physical vertices. The code of the thirteen readouts has weight histogram `{0:1,5:3,6:12,7:12,8:3,13:1}`. The exact check below is independent of the core enumeration used to find the witness; in particular, it checks the added links in the completed graph.

```js
const E=[[0,8],[8,1],[0,2],[0,3],[1,4],[1,9],[9,5],[2,6],[2,10],
 [10,7],[3,4],[3,11],[11,6],[4,12],[12,5],[5,7],[6,13],[13,7]];
const Q=[33639,34684,40944,58135,59148,65408,229607,230652,235627,236656,254103,255116,261120];
const optional=[[10,13],[9,12]],H=E.concat(optional),n=14;
const pc=x=>{let a=0;while(x){x&=x-1;a++}return a};
let deg=Array(n).fill(0);
for(const [a,b] of H){deg[a]++;deg[b]++}
if(deg.some(x=>x<2||x>3)||new Set(H.map(e=>e.slice().sort().join())).size!==H.length)throw Error("host");
for(const q of Q){
 const d=Array(n).fill(0),chosen=E.filter((_,i)=>(q>>i)&1);
 for(const [a,b] of chosen){d[a]++;d[b]++}
 if(d.some(x=>x!==0&&x!==2))throw Error("cycle degrees");
 let S=new Set([chosen[0][0]]),old=-1;
 while(S.size!==old){old=S.size;for(const [a,b] of chosen)
  if(S.has(a)||S.has(b)){S.add(a);S.add(b)}}
 if(S.size!==chosen.length)throw Error("cycle components");
 for(let i=0;i<H.length;i++){const [a,b]=H[i];if(!((q>>i)&1)&&S.has(a)&&S.has(b))throw Error("chord")}
}
if(Q.reduce((a,b)=>a|b,0)!==(1<<E.length)-1)throw Error("support");
let words=new Set([0]);
for(let i=0;i<E.length;i++){
 const row=Q.reduce((s,q,j)=>s|(((q>>i)&1)<<j),0);
 for(const x of [...words])words.add(x^row);
}
const spectrum={};for(const x of words)spectrum[pc(x)]=(spectrum[pc(x)]??0)+1;
if(words.size!==32||spectrum[5]!==3||[1,2,3,4].some(w=>spectrum[w]))throw Error("code");
const d=new Set([0]);
for(const q of Q){const x=q^Q[0];for(const y of [...d])d.add(x^y)}
if(d.size!==16||d.has(Q[0]))throw Error("affine");
if(6*n-2*H.length!==44)throw Error("price");
console.log(spectrum,44);
```
