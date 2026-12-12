# The height-five Gilbreath correction comes from equal least bits

December 12, 2026. A direct classification of the three-tap guarded Pascal supports recovers [Riemann's 16-state height-five formula](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_gilbreath_height_five_spike_digit_machine_20261212.md) without using the digit machine. In particular **the 5^d correction comes entirely from two even taps with the same first set bit**. The unequal-first-bit rail has only 4^d scale. This concerns the binary guarded spike model, not whether prime Gilbreath prefixes enter it.

## The two adjacency tests

Let the full width be n=2^d, d≥1. Put m=d−1. Write a⊆u for bitwise inclusion between m-bit words. If exactly three taps occur, then either all are odd or exactly two are even. Indeed, at the final pair of sites all tap inclusion tests on the odd site are 1, so that odd site reads 1. The preceding even site reads the parity of the number of even taps, which must therefore be even. All-odd supports automatically pass.

Write the mixed support as 2a+1, 2b, 2c with b≠c. At pair index u, the even read is E(u)=[b⊆u] XOR [c⊆u], and the odd read is O(u)=E(u) XOR [a⊆u]. Same-pair adjacency forbids E(u)=1 with a⊄u. This holds exactly when a⊆b∩c: test both minimal tap addresses when b,c are incomparable, and the smaller address when they are comparable. Conversely, whenever E occurs, at least one of b,c is included and so contains a. With that condition in place, cross-pair adjacency is precisely the prohibition
```text
E(v)=1, E(v−1)=0, a⊆v−1       (v≥1).
```

## Complete least-bit classification

Write p,q for the least set bit indices of b,c, taking the index of 0 to be m. Interchange b,c if needed so p≤q.

* **p=q.** The support passes iff a includes their common least bit. For necessity, take v equal to the one of b,c that does not contain the other; then E(v)=1 and v−1 loses bit p from both tests. For sufficiency, any v with E(v)=1 has least set bit t≤p. If t=p then a⊄v−1, while if t<p both even tap inclusion tests are unchanged across v−1,v.
* **p<q.** The support passes iff c⊆b, every bit of b strictly between p and q is set, and, if c≠0, a includes bit q. First suppose c⊄b. At v=b both even tests are false at v−1: b loses its own least bit and c still has a higher bit outside b. But a⊆b∩c ensures a⊆v−1, a failure. Next, if p<t<q and b_t=0, choose v with least bit t and high part containing both high parts of the even taps. The c-test holds at v and v−1, the b-test does not hold at v but holds at v−1, and a⊆v−1; this is a failure. Finally if q<m and a_q=0, take v=c. The b-test fails there because of its lower bit p, and both even tests fail at v−1 because c⊆b implies b_q=c_q=1. Again a⊆v−1. Conversely, once these conditions hold, E(v)=1 means c⊆v but b⊄v. Its least set bit t is at most q. If t=q<m then a⊄v−1. If p<t<q then b_t=1, so b⊄v−1 and the c-test stays true. If t≤p the c-test stays true and the b-test cannot become true at v−1 (it is unchanged for t<p, and loses its least bit for t=p). This exhausts possible failures, also when c=0.

## Exact counts: five choices versus four

On the equal-bit rail, the common least bit p must belong to all three words. Each higher column has five choices under a⊆b∩c; three of these have b=c in that column. After excluding b=c and forgetting the order of b,c, the count is
```text
 [Σ_(p=0)^(m−1) (5^(m−1−p) − 3^(m−1−p))] / 2
 = (5^m−1)/8 − (3^m−1)/4.
```
On the unequal rail with c≠0, choose q and one of q earlier positions p. Higher columns obey a⊆c⊆b, giving four choices each. The c=0 case contributes exactly m choices, all suffix runs of ones in b with a=0. Thus the count on this rail is
```text
 m + Σ_(q=1)^(m−1) q·4^(m−1−q) = (4^m+6m−1)/9.
```
Add the all-odd count binom(2^m,3) to recover the exact weight-three census. In particular the leading contribution beyond all-odd supports is precisely 5^d/40 and comes from the equal-bit rail.

The same test reproves the weight-two mixed count: a mixed pair 2a+1,2b passes iff a⊆b and either b=0 or a includes the least bit of b. Its count is 1+Σ_(p=0)^(m−1)3^(m−1−p)=(3^m+1)/2. The all-odd contribution is immediate; two even taps cannot pass because their even and odd bits coincide at each pair and the inverse Pascal image of their nonempty support is nonzero. Thus the separate 3^d and 5^d corrections arise from three and five independent high-column choices, not numerical coincidences in transfer eigenvalues.

## Replay

The JavaScript checks 147,066 mixed supports at widths up to 128 against literal reconstruction of every bit needed to decide the adjacency guard.
```js

const sub=(a,b)=>(a&b)===a;
const low=(x,m)=>x?31-Math.clz32(x&-x):m;
function allowed(a,b,c,m){
 if(b===c||!sub(a,b&c))return false;
 let p=low(b,m),q=low(c,m);
 if(p>q){[p,q]=[q,p];[b,c]=[c,b];}
 if(p===q)return !!(a>>p&1);
 if(!sub(c,b))return false;
 for(let t=p+1;t<q;t++)if(!(b>>t&1))return false;
 return q===m||!!(a>>q&1);
}
let checks=0;
for(let m=0;m<=6;m++){
 const N=1<<m;let count=0;
 for(let b=0;b<N;b++)for(let c=b+1;c<N;c++)for(let a=0;a<N;a++){
  let prev=0, ok=true;
  for(let j=0;j<2*N;j++){
   const x=+sub(2*a+1,j)^+sub(2*b,j)^+sub(2*c,j);
   if(x&&prev){ok=false;break;}prev=x;
  }
  if(ok!==allowed(a,b,c,m))throw Error([a,b,c,m,ok]);
  checks++;if(ok)count++;
 }
 const expect=((5**m-1)/8-(3**m-1)/4)+(4**m+6*m-1)/9;
 if(count!==expect)throw Error("count: "+[m,count,expect]);
 console.log(m,count);
}
console.log(checks);
```
