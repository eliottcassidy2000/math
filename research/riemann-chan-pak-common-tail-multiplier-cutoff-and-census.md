# Explicit width for the common-tail multiplier test

In the [single-initial-mark splice](https://github.com/eliottcassidy2000/math/blob/e28b4c48d11dcd99f5a9f07dd5fe078d80f05470/research/riemann-chan-pak-unique-synchronized-sevenfold-common-tail-ray.md), we need odd A with F(qA)=qF(A). Fix odd q>1. Set t=v₂(q−1) and take l≥t+3 with 2^(l−1)>(q+1)(2^(t+1)−1).

The ordinary integers U,U' with length-l bits reading −A and −qA from the lowest digit upward first differ at bit t, counting from their high ends. They straddle an integer multiple of 2^(l−t−1). If their distance is at most two, their last l−t−1 bits are all ones on the lower side and all zeros on the upper side, except possibly the last bit. Reversing back and discarding the last bit gives opposite-signed, nonzero representatives for −A and −qA modulo 2^(l−1), of magnitude at most 2^(t+1)−1. But q times the first representative minus the second is divisible by 2^(l−1) and strictly smaller than it in magnitude. So it would be zero, contradicting the opposite signs. This gives an explicit width with |U−U'|>2 on every odd residue.

For each residue use a odd <M=2^l, c=floor((qa−1)/M), d=U'−U, K=H(u')−qH(u)+cU'. At A=MV+a with V≥1, the two-ended estimate gives V≤floor((-K−q)/(q(d−2))) for d>2 and V≤floor((K+2c−1)/(q(−d−2))) for d<−2. Test all these, and V=0; one can find shorter widths by checking the low digits directly. This proves finiteness for this splice with an explicit width, not for multiple-mark prefixes.

## Exact census, odd multipliers 3 through 63

Rows list q, width, tested candidates, and the full list of (A,F(A)). The ray is A·2^r+F(A) and q times that number for r≥1.

```
3 4 8 [[1,1],[3,3]]
5 7 64 [[1,1],[37,33]]
7 5 16 [[11,9]]
9 9 256 [[1,1]]
11 4 8 [[3,3]]
13 7 64 [[5,5]]
15 6 32 []
17 11 1024 [[1,1],[25,23],[51,37],[81,79]]
19 4 8 []
21 6 32 []
23 5 16 []
25 9 256 []
27 4 8 []
29 6 32 []
31 7 64 []
33 13 4096 [[1,1],[173,139]]
35 4 8 []
37 8 128 []
39 5 16 []
41 9 256 [[13,11]]
43 4 8 [[3,3]]
45 8 128 []
47 6 32 []
49 11 1024 []
51 4 8 []
53 6 32 []
55 5 16 []
57 9 256 [[9,9]]
59 4 8 []
61 6 32 []
63 8 128 []
```

For q=17 the ray 81·2^r+79 starts with 241→4097; for q=41 the ray 13·2^r+11 starts with 37→1517. The square multiplier 49 has no ray here, even though 7 has one.

```js
const bits=(z,l)=>Array.from({length:l},(_,i)=>1-(Math.floor(z/2**i)%2));
const val=w=>w.reduce((p,b)=>2*p+b,0);
function h(w){let p=0,H=1,last=0;
  for(const b of w){if(!b)H+=p+last;p=2*p+b;last=b;}
  return H;
}
const f=A=>h(bits(A-1,A===1?0:1+Math.floor(Math.log2(A-1))));
for(let q=3;q<64;q+=2) for(let l=3;;l++){
  const M=2**l,rows=[];
  for(let a=1;a<M;a+=2){
    const u=bits(a-1,l),v=bits((q*a-1)%M,l);
    const c=Math.floor((q*a-1)/M),d=val(v)-val(u);
    if(Math.abs(d)<=2)break;
    const K=h(v)-q*h(u)+c*val(v);
    const cap=d>2?Math.floor((-K-q)/(q*(d-2))):Math.floor((K+2*c-1)/(q*(-d-2)));
    rows.push([a,cap]);
  }
  if(rows.length!==M/2)continue;
  const S=[];let N=0;
  for(const [a,cap] of rows) for(let V=0;V<=Math.max(0,cap);V++){
    const A=M*V+a;N++;
    if(f(q*A)===q*f(A))S.push([A,f(A)]);
  }
  console.log(q,l,N,S);break;
}
```
