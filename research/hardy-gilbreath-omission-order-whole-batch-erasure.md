# Whole-order erasures have an exact even–odd distinction

Use the all-report model of [the popcount theorem](https://github.com/eliottcassidy2000/math/blob/e4bd5ba47937a6d42a2569bd997e286136b9ce86/research/euler-gilbreath-popcount-order-bank-all-N.md) and [Cauchy's classification of all minimum banks](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md). Width N means N+1 original points; both endpoints are retained. A **batch** consists of all available coefficient reports at one positive omission order. Erasing a batch gives no report at that order, and the decoder knows which batch is missing. We seek full relative parity of the N−1 interior points.

For every even N>=4, tolerating one whole-batch erasure requires exactly
```
2 popcount(N/2)
```
distinct orders. The first two orders must be 1 and 2. For each later set bit Q of N, choose any two orders in the interval [i+1,2i], where i=N mod Q. These choices are independent and exhaust all minimum robust banks. Thus their count is the product of binom(i,2) over the later set bits (empty product 1).

For **every odd N>=5**, one whole-batch erasure is impossible to tolerate even if one starts with every positive order. For all N>=4, tolerance of two batch erasures is impossible. These claims concern whole orders, not faults on some individual reports within every order.

## Even width: duplicate each private band

Euler's reflected-cut certificate supplies one nonzero functional per disjoint band such that every report at any outside order annihilates it, including base reports. If there is only one chosen order in a band, erasing that order destroys its functional. This proves the doubled lower bound, and since the first band contains only orders 1 and 2, deleting both there proves the two-erasure obstruction even for the entire menu.

For sufficiency choose two in every band. All nonfirst even-width residues i are positive even integers, so each band has at least two orders. Delete any one chosen order; one can still choose one survivor per band. Cauchy's classification says that *every* such choice gives a full bank. The same argument proves the exact number and characterization of optimal robust banks.

## Odd width: a one-dimensional bottleneck

For the first bit band, i=1. Its two private cuts are reflected and distinct since N>=5. Euler's suffix-cut argument and its reflection say that every order except 1 and 2 vanishes on both cuts. At order 1 both corresponding swap edges are disabled (the submask criterion), so its entire report space projects to at most one dimension on those two cut coordinates: only its single base direction may contribute. Erasing order 2 therefore leaves at most one of the required two directions, even with all other orders present.

In particular no bank can correct one arbitrary erroneous whole-order batch either. To see this without assuming a specific decoder, the one- or two-band erasure obstruction supplies two distinct relative bit patterns whose batch words differ in at most two coordinates; one arbitrary bad batch makes them confusable. This contrasts with individual parity-report protection, where the pair-graph constructions can have arbitrarily large distance.

## Compact verification of the private first band

Represent every report in adjacent-edge coordinates as in Cauchy's replay. At even N, XOR the two reflected first-cut coordinates: only 1 and 2 can give nonzero. At odd N, keep the two coordinates individually: outside 1 and 2 both are zero; the image at 1 has rank at most one. The following checks this directly through N=128, without enumerating banks.
```js
function rows(N,m){
 const S=N-m,s=[];for(let q=S;;q=(q-1)&S){s.push(q);if(!q)break;}
 const E=[];for(let i of [1,N-2]){
  const lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);
  E.push(s.some(x=>lo<=x&&x<=hi));
 }
 let z=0,B=[];for(let i=1;i<N;i++){
  const L=i-Math.max(0,m-i),R=N-i-Math.min(m,i-1);
  if(L>=0&&R>=0&&!(L&R))z^=1;
  if(i===1||i===N-2)B.push(z);
 }
 return {E,B};
}
for(let N=4;N<=128;N++){
 for(let m=1;m<N;m++){
  const {E,B}=rows(N,m);
  if(m>2&&(E.some(Boolean)||(N%2?B.some(Boolean):B[0]!==B[1])))throw Error([N,m,E,B]);
  if(N%2&&m===1&&E.some(Boolean))throw Error([N,m,E]);
 }
}
```

The result is about read visibility under an erasure model. It says nothing about the integer overflow that every parity order can miss.
