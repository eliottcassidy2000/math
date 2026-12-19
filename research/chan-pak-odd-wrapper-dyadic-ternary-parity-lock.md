# The dyadic and ternary clocks of odd cyclic wrappers share exactly one bit

For the strongly connected nested families starting from a singleton (e=1) or transitive triple (e=2), let H_t denote the full Hamilton-path count. Combine the [dyadic clock](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) with the [ternary clock](https://github.com/eliottcassidy2000/math/blob/77ca333d87ad0b9945735b1b6fe8acac44b24d58/research/chan-pak-odd-wrapper-exact-ternary-clock-all-depths.md). For a≥3, b≥e+1, the eventual joint clock modulo 2^a·3^b has period **2^(a−2)·3^(b−e−1)**. It hits every pair of individually allowed residues for which the following parity lock holds, and no others:
```
start                 H_t mod 8 at even / odd t   H_t/3^e mod 3 at even / odd t
singleton                         7 / 3                         1 / 2
transitive triple                 5 / 1                         1 / 2
```
The dyadic residue must be 3 mod 4 for the singleton and 1 mod 4 for the triple; the ternary valuation is exactly e. The lock on the third binary bit and the first nonzero ternary digit is the only remaining condition at increasing precision.

**Proof.** The two separate periodic lists have lengths 2^(a−2) and 2·3^(b−e−1), so their time congruences have gcd exactly two. The time CRT says they are compatible iff their time parities match. The table identifies that parity by testing any two consecutive stable times, for example t=200,201 using the stable bounds of the cited proofs at these low precisions. All higher lists reduce to these low-precision phases. This proves coverage with the stated lcm period, not coverage of exact targets.

**Ternary entry improvement.** The sufficient entry bound 2s of the ternary note improves to **2s−1** for integral odd polynomial starts. In the nilpotent summand K of its stable splitting, B² raises three-adic divisibility by at least one power because B+I is invertible on K and B²(B+I) vanishes modulo three. For an integral odd polynomial P, BP vanishes as a function mod three: at x≡1 the two unit contributions are P(1)+P(−1), and at x≡−1 the same sum occurs; x≡0 is immediate. Projecting BP to K thus starts one power down, after which 2(s−1) further steps suffice. This is not asserted for arbitrary argument vectors.

Thirty-six joint precisions are verified by the replay:
```js
function seq(m,deg,T){let p=Array.from({length:m},(_,i)=>Number(BigInt(i)**BigInt(deg)%BigInt(m))),a=[];for(let t=0;t<T;t++){a.push(p[1]);p=p.map((x,i)=>((i*(i*x+p[(i+1)%m]-p[(i+m-1)%m]))%m+m)%m);}return a;}
function check(a){for(let p=1;p<a.length/4;p++){let b=-1;for(let j=0;j<a.length-p;j++)if(a[j]!==a[j+p])b=j;if(b+p*2<a.length-1)return [b+1,p,a.slice(b+1,b+1+Math.min(p,30))];}}
let checks=0;for(let d of [1,3])for(let a=3;a<=6;a++)for(let b=(d===1?2:3);b<=6;b++){const v=d===1?1:2,r=2**a,s=3**b,L=2**(a-2)*3**(b-v-1),n=200;const X=seq(r,d,n+L),Y=seq(s,d,n+L),set=new Set();for(let t=n;t<n+L;t++){const x=X[t],y=Y[t],sign=x%8===(d===1?7:5)?1:2;if(y%(3**(v+1))!==sign*3**v||x%4!==(d===1?3:1))throw Error([d,a,b,t,x,y]);set.add(x+":"+y);}if(set.size!==L)throw Error("distinct");checks++;}console.log(checks);
```
