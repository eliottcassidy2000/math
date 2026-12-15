# The two linear gauge bits inside an exact feedback norm

The [unit-gauge classification](https://github.com/eliottcassidy2000/each-problem/blob/bc30bba0a2815fbb9253fbaa0a51d0bc9e13b174/gilbreath/feedback-unit-gauge-and-hidden-norm-digit.md) keeps both the norm and the linear bit h'(1), in the coordinate z=1+t. The [exact finite-feedback count](https://github.com/eliottcassidy2000/math/blob/92d366b0ea7e524a0bfcf00e56fa9e6adc69194b/research/gilbreath-finite-feedback-norm-count-and-fibers.md) counts all shortest polynomial laws for each target, without that bit. These two calculations combine into an exact minimum-memory rule and an asymptotic for when the extra bit costs a slot.

Let P(u), P(0)=1, be attainable, of degree n, with u=z+z^(-1). A shortest polynomial feedback h(z) has degree n and constant term 1. For a split irreducible factor f of degree d and multiplicity m, independently assign j of its m copies to one lift g(z) and the rest to g*(z)=z^d g(1/z), 0≤j≤m. Inert factors have forced multiplicities. In this product every factor has value 1 at z=1; the linear bits of factors therefore add. Since (g*)'(1)=g'(1)+d in F₂, each split factor offers m+1 choices, alternating their linear-bit contribution exactly when d is odd.

Consequences:
- **Both bits occur at degree n iff some odd-degree split factor is present.** Otherwise there is one forced bit at degree n, and the other first appears at degree n+1, by multiplying by z. Such a delay keeps the norm unchanged.
- If M is the product of (m+1) over all split factors, the two shortest counts sum to M. The absolute difference is the product of (m+1) over the even-degree split factors, times one factor for each odd-degree split factor: 0 for odd m, 1 for even m. The sign of the difference is obtained by taking j=0 in all reciprocal choices and evaluating that law's linear bit. In fact for each odd-degree factor the alternating sum over j=0,…,m is zero or one, and for even degree it is m+1.
- The first positive-degree forced example is P=1+u²: h=z²+z+1 has bit 1, and the shortest bit-0 law is z·h. At P=1+u²+u³, the reciprocal degree-three laws z³+z+1 and z³+z²+1 give the two bits without extra memory.

## How often does a bit have a memory cost?

Let b_n count attainable degree-n targets with only one shortest bit. Inert factors have even multiplicity and even-degree split factors are free; odd-degree split factors are excluded. So b_n=0 for odd n, and the generating series is
```
B(X) = product over even-degree split f of (1-X^deg(f))^(-1)
       times product over inert f of (1-X^(2 deg(f)))^(-1).
```
There are 2^(d−1)/d + O(2^(d/2)) split irreducibles in degree d: the trace of the inverse of a nonzero field element is a balanced test up to the excluded zero, and deleting elements in proper subfields changes the count by O(d·2^(d/2)) before division by d. The splitting trace test is the one in the cited exact norm count. The terms beyond first order for the even split factors, all inert factors, and the errors in the first-order counts are analytic in |X|<1/sqrt(2). Thus
```
B(X) = H(X²) (1−4X²)^(-1/4),
```
where H is analytic for |X²|<1/2 and H(1/4)>0. The factor follows by summing (2^(d−1)/d)X^d over even d. By the binomial coefficients and convolution against the exponentially decaying coefficients of H at 1/4,
```
b_(2m) ~ H(1/4) * 4^m / (Gamma(1/4) m^(3/4)).
```
Among attainable even-degree targets, whose count is of order 2^n/sqrt(n) by the exact norm count, the forced-bit fraction is therefore of order n^(-1/4). This is a statement about enumerated finite polynomial laws; neither the polynomial factorization nor a choice of gauge supplies a true prime carry.

## Replay

The two shortest counts and the factor-product imbalance were checked for 3,051 attained targets through degree 14. At degree 14 there were 1091 forced targets and 377 with both bits.

```js
function verify(D=14){
 const deg=x=>31-Math.clz32(x), pc=x=>{let q=0;for(;x;x&=x-1)q^=1;return q};
 const mul=(a,b)=>{let w=0;for(;b;b>>=1,a<<=1)if(b&1)w^=a;return w};
 const rem=(a,b)=>{for(;a&&deg(a)>=deg(b);)a^=b<<(deg(a)-deg(b));return a};
 const quot=(a,b)=>{let q=0;while(a&&deg(a)>=deg(b)){let d=deg(a)-deg(b);q^=1<<d;a^=b<<d}if(a)throw Error('nonfactor');return q};
 const rev=(a,d)=>{let b=0;for(let i=0;i<=d;i++)if(a>>i&1)b|=1<<(d-i);return b};
 const irr=[];for(let f=3;f<(1<<(D+1));f+=2){let d=deg(f);if(!irr.some(g=>2*deg(g)<=d&&!rem(f,g)))irr.push(f)}
 let tested=0;const fixed=[],both=[];let firstForced=null,firstBoth=null;
 for(let n=0;n<=D;n++){
  const bank=new Map();
  for(let h=(n?((1<<n)|1):1);h<(1<<(n+1));h+=2){
   if(!pc(h))continue;
   const N=mul(h,rev(h,n)),j=pc(h&0xaaaaaaaa),v=bank.get(N)??[0,0];v[j]++;bank.set(N,v);
  }
  let x=0,y=0;
  for(const [N,c] of bank){
   let R=N,tot=1,gap=1;for(const g of irr){
    if(!rem(R,g)){
     let e=0;while(!rem(R,g)){R=quot(R,g);e++;}
     const d=deg(g), h=rev(g,d);
     if(h!==g){
      if(g>h)continue;
      tot*=e+1;
      gap*=d%2?(e%2?0:1):e+1;
     }else if(e%2)throw Error('odd inert');
    }
    if(R===1)break;
   }
   if(R!==1||tot!==c[0]+c[1]||gap!==Math.abs(c[0]-c[1]))throw Error('mismatch '+JSON.stringify([R,N,n,tot,c,gap]));
   tested++;if(c.every(Boolean)){y++;if(!firstBoth)firstBoth={n,N,c};}else{x++;if(n&&!firstForced)firstForced={n,N,c};}
  }
  fixed.push(x);both.push(y);
 }
 return{tested,fixed,both,firstForced,firstBoth};
}
const got=verify();
console.log(got);
```
