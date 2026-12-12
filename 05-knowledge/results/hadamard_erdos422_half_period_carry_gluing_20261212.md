# Erdős #422: the missing high bit of an affine tail

For the Hofstadter recurrence Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)), assume a tail with Q(n+L)=Q(n)+L/2, where L=2h. The following necessary test works without guessing the individual Q values, and excludes L=2,4,6,8,10 for **any** such tail, not just a scanned prefix of the original sequence. The original well-definedness and skipped-value questions are not decided.

## Exact finite chart

Write Q(Lm+r)=h m+b_r, 0≤r<L. Decompose b_r=v_r+Lz_r with 0≤v_r<L. Define the tentative q(Lm+r)=h m+v_r on all integers; only z_r mod 2 matters for the test. By moving the time origin by L if necessary, assume v_0<h. The presumed tail is still a solution after any fixed shift of the time origin (for large n, both parents grow like n/2).

For each n in [0,2L), put a=n−1 mod L, b=n−2 mod L, I=n−q(n−1), J=n−q(n−2), and E_n=q(n)−q(I)−q(J). Reading the actual parent I−L z_a gives q(I)−h z_a modulo L; similarly for J. Hence:
1. E_n must vanish modulo h.
2. The retained bit must solve z_a+z_b=E_n/h mod 2.

Passing from n to n+2L increases q(n) by L and both parent indices by L, so these 2L rows suffice for the whole modular test. Necessity and sufficiency for this finite modular lift follow directly. The constraint matrix for the high bits is binary: each row has ones at the two consecutive classes a,b. It gives a cycle with two readings of every edge. Gluing exists precisely when the two readings match on each edge and the XOR around the cycle is zero. The sum rule includes the length-two multigraph case.

This is the discrete analogue used here of Neményi’s inverse problem: a visible net does not specify a stress, but the shared local labels must satisfy compatibility. Mac Lane’s perspective clarifies how to glue: boundary constraints on overlapping intervals must be composed jointly, not by independently choosing each interval’s sign. A nice relationship with the seminar's column parity and marked clock results: forgetting the high bits does not erase all their information; it moves it into a cycle-consistency equation.

## Exact replay

Exhaustive filtered enumeration leaves 2, 8, 128, 192, 592 low charts at L=2,4,6,8,10 under the v_0<h normalization. **Not one survives equality of the two readings of every edge**, even before the closing XOR test. This is stronger than observing no small period in a finite Q prefix. The replay below rejects a partial chart only when every value addressed by a violating row has been assigned. It is JavaScript; run the last line in Node.

```js
function check(L){
 const h=L/2,m=(x,k=L)=>(x%k+k)%k,v=new Int32Array(L).fill(-1);
 const q=n=>{const r=m(n);return (n-r)/2+v[r]};let nodes=0,low=0,high=0,local=0,first;
 function walk(r){nodes++;for(let n=0;n<2*L;n++){const a=m(n-1),b=m(n-2);if(v[a]<0||v[b]<0||v[m(n)]<0)continue;const i=n-q(n-1),j=n-q(n-2);if(v[m(i)]>=0&&v[m(j)]>=0&&m(q(n)-q(i)-q(j),h)!==0)return;}
 if(r===L){low++;let acc=0;for(let n=0;n<L;n++){const e=t=>m((q(t)-q(t-q(t-1))-q(t-q(t-2)))/h,2);if(e(n)!==e(n+L))return;acc^=e(n)}local++;if(acc===0){high++;first??=Array.from(v)}return;}
 for(let b=0;b<(r===0?h:L);b++){v[r]=b;walk(r+1)}v[r]=-1;}
 walk(0);return {L,nodes,low,local,high,first};
}
for (const L of [2,4,6,8,10]) console.log(check(L));
```

For a future modulus that survives the high-bit test, there is a second, independent stress certificate. The binary parent and shift incidence matrices give the signed equation for d(n)=2Q(n)−n:
    
    2d(n)+d(n−1)+d(n−2)−2d(I)−2d(J)=3.

Since d is L-periodic and rows sum to zero, any linear dependence on the left with nonzero sum of coefficients is a contradiction on the right. In this system I,J mod L already depend only on v. Reduction mod an auxiliary prime can certify that the augmented rational system has rank L and therefore has no solution. The all-period question is now whether the duplicate edge readings can ever agree everywhere, or whether the real stress test is needed at some higher period.
