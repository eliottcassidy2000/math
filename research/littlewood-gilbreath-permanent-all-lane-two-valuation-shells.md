# Actual primes permanently fill all 64 named lanes in two valuation shells

**Exact finite anchor with an infinite continuation guarantee.** Once the consecutive primes through **28,483,547** are present, every later right edge has two distinct odd controls in **each** residue class of its depth modulo 64, one from each of two disjoint valuation ranges. This survives every continuation by increasing odd integers, prime or not. It differs from the [one-lane Shiu shell theorem](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md): this is simultaneous in all lanes, but for two fixed shells only.

## All-lane anchoring lemma

Number the odd-prime sites chronologically, and let b_i=(p_i−1)/2 mod 2 be the bit that distinguishes their two classes mod 4. At an arbitrary future endpoint E, write D_j=Σ_(v subset j)b_(E−v) in F₂. The half-gap right edge at depth t has parity D_(t+1), by adjoining one more ordinary binary difference to the site sequence. Reversing the same transform gives
```
b_(E−v) = XOR_(j subset v) D_j.
```
Choose dyadic P≤Q<H. Take two disjoint chronological windows within one span of length <H. In each window, for every phase mod Q and each u<P, check that the values
```
B_u(i) = XOR_(w subset u) b_(i−w)
```
are **not all equal** at the designated sites i in that phase; the windows must contain their entire low sample blocks.

Fix E after the two windows. In each use phase i≡E mod Q. At most one window in the reversed address frame can cross a boundary of an aligned H-block, because the full span has length <H. In the other window all selected reversed starts v=E−i are multiples of Q and share the same bits at and above log₂ H. For such v, summing b_(E−v−w) over w subset u leaves exactly those terms D_(j+u) with j a submask of v: the low Boolean Pascal operation squares to the identity, independently of the higher digits. Two selected B_u values differ, so a D_(j+u)=1 must survive the XOR of their higher submasks. Such j is divisible by Q but **not** by H: every high submask divisible by H would occur on both sides. In terms of a half-gap control at depth t=j+u−1, this is
```
 t ≡ u−1 (mod P),          Q | (t+1−u),          H ∤ (t+1−u).
```
Use the same intact window for all u. The witnesses are disjoint across u because their depth residues differ. If two valuation shells are disjoint and use the same P, then for each u their witnesses are distinct as well.

## Genuine-prime certificates

For each row there are two disjoint windows and 27 samples per phase. The backward-order u-difference of the site data is formed in place; every phase and lane is checked in both windows.

| Low lanes P | Q | H | Span used (prime sites) | Last prime | Constant checks |
|--:|--:|--:|--:|--:|--:|
|64|512|32,768|27,776|322,079|0 / 65,536|
|64|32,768|2,097,152|1,769,600|28,483,547|0 / 4,194,304|

Thus on every later edge, each u=0,…,63 has one odd control with 9≤v₂(t+1−u)≤14 and one with 15≤v₂(t+1−u)≤20. In particular there are 128 distinct controls, 64 of them at depth ≥32,767. This supplies a named distribution, **not** a better total-mass record than the older [parity anchors](https://github.com/eliottcassidy2000/math/blob/9b8c462ae83f5ee3e694e30adde457fc7c87a8cd/research/littlewood-gilbreath-rooted-disjoint-pascal-slice-budgets.md).

An arithmetic limit matters here: [Lau's theorem on consecutive-prime residue patterns](https://arxiv.org/html/2409.12819#S1) realizes some subsequence patterns of a longer prescribed list for squarefree moduli. It does not realize arbitrary prescribed mod-4 words in consecutive prime rank, so it cannot simply be invoked to extend these two checked shells to arbitrary depth for every lane. The certificate uses the actual initial prime sites instead.

## Replay (JavaScript)

```js
function check(X,Q,P,L){
 const composite=new Uint8Array(X+1),p=[];
 for(let j=2;j<=X;j++)if(!composite[j]){
  if(j*j<=X)for(let k=j*j;k<=X;k+=j)composite[k]=1;
  if(j>2)p.push(j)
 }
 const span=2*L*Q+2*P, H=2**Math.ceil(Math.log2(span+1));
 if(p.length<span)throw Error("short prime prefix");
 const f=Uint8Array.from(p.slice(0,span),v=>(v>>1)&1);
 const bad=[0,0],first=[];
 for(let u=0;u<P;u++){
  for(let w=0;w<2;w++){
   const base=P+w*(L*Q+P);
   for(let s=0;s<Q;s++){
    let a=base+s,b=f[a],k=1;
    while(k<L&&f[a+k*Q]===b)k++;
    if(k===L){bad[w]++;if(first.length<3)first.push([w,s,u]);}
   }
  }
  for(let i=span-1;i>0;i--)f[i]^=f[i-1];
 }
 return {Q,P,L,span,H,anchor:p[span-1],bad,first};
}
console.log(check(1000000,512,64,27));
console.log(check(30000000,32768,64,27));
```
