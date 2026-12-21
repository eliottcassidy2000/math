# The raw101 guard ceiling also raises the CRT price

Extend the [global CRT-modulus bound and joint count/ceiling bound](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-weighted-crt-price-and-joint-guard-frontier.md). At the same fixed base phase, if the largest guard prime is bounded by B, the entire CRT modulus has the following necessary digit counts (not asserted optimal):

| B | Minimum decimal digits |
|--:|--:|
| 4201 | 1783 |
| 4250 | 1780 |
| 4300 | 1779 |
| 4400 | 1777 |
| 4500 | 1777 |

The unrestricted bound is 1,776 digits. For instance any solution using only primes through 4,201 would require at least 1,783 digits; the published count certificate there separately requires at least 549 guards. This remains a bound on the modulus, not its least representative.

Use the [earlier integral weight vector](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-weighted-capacity-dual-and-bounded-guard-panel.md), whose total W is 38,289,915. Define C_p as its largest safe-residue weight and b_p=bitlength(p^32)−1. For each integer price q in the table below, the positive surplus is T=Σ_{101<p≤B} max(1000 C_p−q b_p,0). Every panel below that ceiling consumes at least ceil((1000W−T)/q) in b-budget, because 1000 C_p is at most q b_p plus its positive surplus. Adding the base budget 4066 and comparing 2^(budget+4066) to a power of 10 by integer arithmetic gives the digit bound. No exact optimization of price or weights is needed.

```
B     q       T             extra bit price   digits
4201 82800 22935221000 185444 1783
4250 85400 22480118200 185127 1780
4300 87200 22162953000 184943 1779
4400 88300 21970523200 184818 1777
4500 89200 21811978600 184731 1777
```

```js
// X is the list of marked offsets, H the sorted live holes, w the linked first weights.
function replay(X,H,w){
 const C=[];
 for(let p=103;p<=4500;p+=2){
  let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}
  if(!prime)continue;
  const ban=new Uint8Array(p),wt=new Int32Array(p);
  for(let x of X)ban[x%p]=1;
  for(let i=0;i<H.length;i++){const r=H[i]%p;if(!ban[r])wt[r]+=w[i];}
  C.push([p,(BigInt(p)**32n).toString(2).length-1,Math.max(...wt)]);
 }
 const W=w.reduce((a,b)=>a+b,0);
 if(W!==38289915)throw Error("weights");
 for(const [B,q,T,bits,digits] of [[4201,82800,22935221000,185444,1783],[4250,85400,22480118200,185127,1780],[4300,87200,22162953000,184943,1779],[4400,88300,21970523200,184818,1777],[4500,89200,21811978600,184731,1777]]){
  const U=C.filter(x=>x[0]<=B).reduce((s,[p,b,c])=>s+Math.max(1000*c-q*b,0),0);
  if(U!==T||Math.ceil((1000*W-U)/q)!==bits)throw Error(B);
  if((1n<<BigInt(bits+4066))<=10n**BigInt(32*(digits-1)))throw Error("digits");
 }
}
```

The largest-guard objective and the multiplicative CRT objective do not move together: removing high-prime options raises the minimum modulus provable from the same set of weights. No consecutive-prime run is asserted.
