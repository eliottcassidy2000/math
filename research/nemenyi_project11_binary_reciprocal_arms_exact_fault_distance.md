# Exact binary fault distance of the two complete reciprocal arms

In the [signed-recurrence model](https://github.com/eliottcassidy2000/math/commit/c5f8e175fcc3ec8f712cb6e6d4364febc9320e87), compare the first n+1 coefficients of 1/P(t) and the first n+1 of 1/P*(t), where P is a degree-n polynomial, P*(t)=t^nP(1/t), and both endpoints are units. The separately faultable symbols are these normalized reciprocal coefficients. Over F2 all unit endpoints equal 1. For n≥2, the exact minimum distance is

```
4   if n = 2 or 3;
3   if n = 6 or 11;
2   at every other n.
```

At n=1 there is only one head. In particular the disappearance of the odd-characteristic sign pair improves the distance at only four binary degrees; it gives no improvement uniformly in n.

## Infinite binary two-symbol witnesses

Each complete arm determines its head by truncated inversion, so distinct heads disagree in at least one symbol on each arm. To achieve equality, take D(t)=P+Q=t^k and observe

```
1/P + 1/Q = t^k / (P²+t^k P).
```

Thus the forward reciprocal disagreement has exactly one term through degree n when P²+t^k P≡1 mod t^(n−k+1). Use the same criterion after reversing, with exponent n−k.

- **n divisible by four.** Set n=4r, k=2r, and P=1+t^r+t^(3r)+t^(4r). The square at degree 2r cancels the single term at that degree from t^kP, and no other positive term has degree ≤2r. The head is reciprocal, so the other arm works identically.
- **Unbalanced central change.** Choose positive even k with 2k<n<5k/2. Set P=1+t^(k/2)+t^n and Q=P+t^k. Forward, the first possible nonconstant term after cancellation lies at 3k/2>n−k. Reverse, the toggled exponent n−k exceeds k, and the first nonconstant term in the reversed square is 2n−k>k. Both complete arms thus see just one changed symbol. For all n≥21 the open interval (2n/5,n/2) contains an even integer. The same template works at n=9,13,14,17,18,19.

Together these cover every remaining n except n=5,7,10,15 and the four exceptional degrees in the answer. Here are the four additional distance-two witnesses, encoding the coefficient of t^i by bit i in a nonnegative integer.

| n | P | Q | Disagreement indices (zero arm, reversed arm) |
|---:|---:|---:|---:|
| 5 | 39 | 57 | (1,1) |
| 7 | 219 | 255 | (2,2) |
| 10 | 1037 | 1053 | (4,6) |
| 15 | 32841 | 37377 | (3,3) |

In degree 15 the two heads are 1+t³+t⁶+t¹⁵ and 1+t⁹+t¹²+t¹⁵, illustrating why a single toggled head coefficient is not needed for a two-symbol reciprocal discrepancy.

## Finite exceptions

Enumerate the 2^(n−1) binary monic heads with unit constant coefficient and compare the two reciprocal words. The four exhaustive minima occur on the following witnesses:

| n | P | Q | Disagreement masks (zero arm, reversed arm) |
|---:|---:|---:|---:|
| 2 | 5 | 7 | (6,6) |
| 3 | 9 | 11 | (14,4) |
| 6 | 67 | 71 | (36,16) |
| 11 | 2049 | 2065 | (272,128) |

These are small finite lower-bound certificates in addition to the uniform constructions: the replay below compares 524,279 unordered pairs across the four exceptional degrees. It also checks 123 instances of the general and finite distance-two witnesses through degree 128. An alternative way to check specifically for distance two is to flip one symbol in the first arm, invert to a candidate head, reject a nonunit terminal coefficient, and test the other arm; the involutive truncated inversion makes this exhaustive.

Thus the binary complete-arm model always detects one bad symbol for n≥2, but uniformly cannot correct one. At n=2,3,6,11 it **can** correct one wrong symbol. This difference is about faults *after* anchor removal, not faults in the raw source quotient before division by a known unit. It also does not assert that an actual capped pivot family contains the sparse witnesses above. Compare the [two-reciprocal-jet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/65af1cd2f44ab1524802e916f7944ccc8090a07d/abstract-concepts/two-reciprocal-jets-reconstruct-one-auxiliary-form.md) and the [certified, slack-dependent two-arm prolongation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5fc7aa58aba70452966034e3da0850f9be41d2a8/sources/project11-certified-ferrers-pivot-two-armed-read-20261215.md).

```js
function pop(x){let q=0;while(x){x&=x-1;q++;}return q;}
function bits(x,n){return Array.from({length:n+1},(_,i)=>(x>>>i)&1);}
function inv(a){let b=[1];for(let j=1;j<a.length;j++){let v=0;for(let k=1;k<=j;k++)v^=a[k]&b[j-k];b.push(v);}return b;}
const enc=a=>a.reduce((s,x,i)=>s|(x<<i),0);
const sig=a=>[inv(a),inv(a.slice().reverse())];
const support=(a,b)=>sig(a).map((x,j)=>x.flatMap((v,i)=>v!==sig(b)[j][i]?[i]:[]));
let pairs=0,found=[];
for(const n of [2,3,6,11]){let A=[];for(let b=0;b<(1<<(n-1));b++){let a=bits((1<<n)|1|(b<<1),n);A.push(sig(a).map(enc));}
 let d=Infinity;for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){d=Math.min(d,pop(A[i][0]^A[j][0])+pop(A[i][1]^A[j][1]));pairs++;}
 if(d!==(n<=3?4:3))throw Error("lower");found.push([n,d]);}
const special={5:[39,57],7:[219,255],10:[1037,1053],15:[32841,37377]};let templates=0;
for(let n=4;n<=128;n++){if(n===6||n===11)continue;let a,b;if(special[n]){[a,b]=special[n].map(x=>bits(x,n));}
 else{a=Array(n+1).fill(0);a[0]=a[n]=1;let k;if(n%4===0){k=n/2;a[n/4]=a[3*n/4]=1;}
 else{k=2*Math.floor((n-1)/4);if(!(2*k<n&&2*n<5*k))throw Error("coverage "+n);a[k/2]=1;}b=a.slice();b[k]^=1;}
 const w=support(a,b);if(w.some(x=>x.length!==1))throw Error("upper "+n);templates++;}
console.log({pairs,found,templates});
```
