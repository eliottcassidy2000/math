# Exact prime and sevenfold partners in the common-tail family

The [cyclic-shore no-partner theorem](https://github.com/eliottcassidy2000/math/blob/42c31626d16242f615b57b24359ed878ee3cfbe7/research/chan-pak-cyclic-shores-no-sevenfold-partner.md) does not extend to the common-tail construction. This uses the [binary counting and length cutoff](https://github.com/eliottcassidy2000/math/blob/caf8e59fe282c4d955cb61505a3b1c969b1d47ec/research/heraclitus-chan-pak-common-tail-binary-count-and-31.md), independently [derived by Weil](https://github.com/eliottcassidy2000/math/blob/b4e94f6e1bd067c4d84bf6f806d4fd3604f769dc/research/weil-chan-pak-one-marked-tail-exact-count-and-dyadic-clock.md). The question here is exact integer partners, not residue reachability.

## First exact partner and finite census without an order cutoff

The first prime p for which both p and 7p occur at a common tail is **31**:

    101010     → 31
    100110010  → 217 = 7·31.

Both are strong: the final hub points back to the first vertex and receives the final ordinary forward arc, making the whole ordered chain into a directed cycle. The 217 side needs four common-tail reversals, sharply; the 31 side needs three. Further pairs include 37→259 and 127→889. There are 53 paired primes p≤1000. The old sevenfold shell example 113→791 is complementary: neither count occurs in the common-tail family.

The completeness check is finite for a mathematical reason: for full count H>1 the normalized word begins with 1 and ends with 0. Its final-zero contribution alone is at least 2^(L−2), so all words with H≤7000 have L≤14. There is no unexamined larger order for that range, even though leading zeros and trailing ones may be added without changing the count.

## A fixed prefix still cannot give a sevenfold pair

The two witness words do not merely append zeros to the same marked prefix. In fact **no fixed prefix can give a count and its sevenfold partner by varying its trailing zero run**.

Absorb trailing zeros of the prefix into the run, so the prefix's represented positive integer P is odd and its word ends in 1. Let F(P) denote its full count before appending zeros, and c(P)=F(P)−P+(P mod 2) for any nonempty binary word starting in 1. The binary formula gives c(1)=1, c(2P)=c(P) and c(2P+1)=c(P)−P−(P mod 2). Thus c is always odd and at most 1. Appending r≥1 zeros yields N_r=P·2^r+c(P); if r=0 the unchanged word ends in 1 and can be normalized by deleting that suffix, so the claim here concerns the growing run with at least one zero.

If N_s=7N_r and s>r≥1, then P(2^s−7·2^r)=6c. Taking two-adic valuations gives r=1. Substituting c=F(P)−P+1 yields P(2^(s−1)−4)=3(F(P)+1)>0, hence s≥4. The earlier equation then implies P≤3c≤3. But c(3)=−1, and P=1 would require 2^(s−1)=10. Neither works. Changing the marked prefix, not merely lengthening one unmarked suffix, is therefore necessary for these exact partners.

This produces a finite set of certified prime pairs in one sparse family; it does not prove exact p and 7p coverage in general.

```js
const cap=7000,N=2+Math.floor(Math.log2(cap-1)),seen=new Map();
for(let n=2;n<=N;n++)for(let i=0;i<(1<<(n-2));i++){
const w=((1<<(n-1))|i<<1).toString(2);let P=0,e=0,H=1;
for(const x of w){const b=+x;if(!b)H+=P+e;P=2*P+b;e=b;}
if(H<=cap&&!seen.has(H))seen.set(H,w);
}
function prime(p){if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;}
const out=[...seen.keys()].filter(p=>p<=cap/7&&prime(p)&&seen.has(7*p)).sort((a,b)=>a-b);
if(out.length!==53||out[0]!==31||seen.has(113)||seen.has(791))throw Error(JSON.stringify(out));
const min={};for(const H0 of [31,217,37,259,47,329,127,889]){
const W=[];const nmax=2+Math.floor(Math.log2(H0-1));
for(let n=2;n<=nmax;n++)for(let i=0;i<1<<(n-2);i++){
const w=((1<<(n-1))|i<<1).toString(2);let P=0,e=0,H=1;
for(const x of w){const b=+x;if(!b)H+=P+e;P=2*P+b;e=b;}if(H===H0)W.push(w);}
min[H0]=W.sort((a,b)=>a.replaceAll("0","").length-b.replaceAll("0","").length||a.length-b.length).slice(0,5);}
console.log({out,min});
```
