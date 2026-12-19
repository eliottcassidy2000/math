# The exact linear rank of all Rule 150 singleton word counts

Let R(n) be the dimension over Q spanned by the sequences in time (t\mapsto N_w(t)), one for each nonzero width-n spatial word w, on the public Rule 150 singleton. Thus R(n) is the least number of scalar coordinates in a register with a **fixed linear output map** for all these counts (the update need not itself be a fixed linear operator). The four- and five-counter results for widths three and four extend to every width:

    R(1..5) = 1, 2, 4, 5, 9
    R(n) = R(ceil(n/2)) + R(ceil(n/2)+1),   n≥6.

At widths 8, 16, 32 and 64 the ranks are **14, 32, 68, 140**. There is an exact linear-scale oscillation: putting k=ceil(n/2)−1 and choosing dyadic p with 2p≤k<4p,

    R(n) = 5k−p   if k≤3p,
           4k+2p if k≥3p.       (n≥5)

Thus the normalized liminf is **9/4**, and the limsup is **7/3**. This is a rank, not the quadratic number of distinct words or the number of words on one row.

## Why the chart overlaps do not lose rank

Split a count sequence into its even- and odd-time subsequences. The [four chart inversions and their eight duplicate incidences](https://github.com/eliottcassidy2000/abstract-structures/blob/256d0cca2e969688767fa5a82c69e1b5cc00a55f/abstract-concepts/rule150-singleton-all-width-spatial-word-inventory.md) give the upper bound. At width n the longest even chart has parent width h=ceil(n/2), and the longest odd chart has width h+1. Counts of shorter nonzero words are sums of counts of their longer extensions. We show both full component spaces can be read out separately.

1. **Even component.** Except for the two boundary singletons, an even-chart nonzero word has no odd preimage. At even width both even charts have equal parent length: move a boundary singleton inward by taking the other start parity. At odd width the shorter even chart places all nonzero symbols strictly inside the boundary sites, so its whole parent histogram is readable separately. Extend a boundary singleton of that shorter parent window on the missing side. Its two extensions are the desired boundary singleton and the double-boundary word. If the latter occurs, its fine even image has no odd preimage by the overlap theorem; otherwise its count is zero. Subtraction recovers the missing long even-parent count. Hence the full even component is independent.
2. **Odd component.** Subtract any even components already recovered. Each longest odd parent whose fine word is not a period-three template is now read individually. For the three exceptional fine templates, the two odd chart inverses decimate the same 110 clock, starting at successive fine residues: one starts at fine index −1 and reads every other coefficient; the other starts at index 0. Therefore after labeling the three coarse phases they differ by a nontrivial three-cycle. At odd width the shorter parent is first extended on the right: its period-three extension supplies one of the long phases, while the alternative extension is nonperiodic and its count is already available (or zero). So the three remaining readouts, up to known terms, are the three sums of consecutive phase counts around a 3-cycle. The matrix (I+P) for that cycle has determinant 2, hence recovers all three over Q.

This yields the lower bound and proves equality. The [four-counter](https://github.com/eliottcassidy2000/math/blob/6620345781124658926084f37b5ab9c9e64c2bd5/research/rule150-all-width-word-populations-four-counter-register.md) and [five-counter](https://github.com/eliottcassidy2000/math/blob/ee415a61299cec3ff789f0e05d0c49974bb1fbfd/research/rule150-half-scale-four-tile-five-counter-word-counts.md) theorems give the two middle bases. Width five has upper bound R(3)+R(4)=9 by the charts, with rank-nine finite witness in the replay. The smallest widths follow from total population and the equality of the 01 and 10 counts.

For the formula put V(k)=R(2k+2). Then V(2k)=2V(k) and V(2k+1)=V(k)+V(k+1) for k≥2. This is exact linear interpolation under dyadic refinement between V(2)=9, V(3)=14 and V(4)=18. The replay's modular ranks give independent rational lower witnesses through width 65. All counts are for the moving spatial observable on Rule 150, not the stationary Rule 30 center.

```js

const P=65521,T=260,rows=[];
let x=1n;for(let t=0;t<T;t++){rows.push(x);x^=(x<<1n)^(x<<2n);}
function modrank(V){
 const basis=new Map();
 for(const w of V){const v=Int32Array.from(w);for(let i=0;i<v.length;i++)if(v[i]){
   if(basis.has(i)){
    const q=basis.get(i),u=v[i];for(let j=i;j<v.length;j++)v[j]=(v[j]+P-u*q[j]%P)%P;
   }else{
    let a=1,b=v[i],n=P-2;while(n){if(n&1)a=a*b%P;b=b*b%P;n>>=1;}
    for(let j=i;j<v.length;j++)v[j]=v[j]*a%P;basis.set(i,v);break;
   }
 }}
 return basis.size;
}
function sample(n){
 const mask=(1n<<BigInt(n))-1n,V=new Map();
 for(let t=0;t<T;t++)for(let z=rows[t]<<BigInt(n-1);z;z>>=1n){
  const w=z&mask;if(w){if(!V.has(w))V.set(w,new Int32Array(T));V.get(w)[t]++;}
 }
 return modrank(V.values());
}
const R=[0,1,2,4,5,9];
for(let n=6;n<=65;n++){const h=(n+1)>>1;R[n]=R[h]+R[h+1];}
for(let n=1;n<=65;n++)if(R[n]!==sample(n))throw Error(n);
function piece(n){const k=Math.ceil(n/2)-1;let p=1;while(k>=4*p)p*=2;return k<=3*p?5*k-p:4*k+2*p;}
for(let n=5;n<=65;n++)if(R[n]!==piece(n))throw Error("closed form");
console.log({checks:65,rank8:R[8],rank16:R[16],rank32:R[32],rank64:R[64]});
```


## Characteristic two: the same recurrence, a different slope

Reducing all count sequences modulo 2 gives the same rank recurrence for n≥6, now with bases **(1,1,2,3,5)**. The loss compared to rational rank is exactly **2ceil(n/2)−2** for n≥5. The normalized liminf and limsup become **5/4** and **4/3**.

Although the odd-chart matrix I+P is singular mod 2, its nullspace consists of equal coordinates on the three phases. One phase count is always even. In fact one of the three 110 phases is palindromic. For even width every occurrence of that palindrome has a distinct mirror, since the singleton row's reflection axis is an integer site. For odd width a mirror-fixed occurrence would have to center the palindrome at the row's actual center; a palindromic 110-template has middle bit 0, whereas this singleton's center is 1 at every time. The latter follows directly by looking at the central coefficient of the even and odd dyadic update: both inherit the central coarse coefficient. Thus the palindromic phase is the known zero coordinate mod 2, and I+P is injective on the remaining space. All boundary subtractions above work mod 2 as written.

For width three the four-counter recurrence reduces mod 2 to A=1, C=D and B+C=1 (the relations hold initially and are preserved by both time digits). Thus at most two count sequences are needed. At width four only E can add one more, by the five-counter theorem. Width two has equal 01 and 10 counts, while 11 is a palindrome of even width and hence even. Width five uses the chart upper bound 2+3=5. The direct binary lower witnesses in the replay match these bounds. Applying the preceding interpolation now starts at V(2)=5, V(3)=8, V(4)=10, removing exactly 2k from the rational formula.

```js
const Q=[0,1,1,2,3,5];
for(let n=6;n<=65;n++){const h=(n+1)>>1;Q[n]=Q[h]+Q[h+1];}
function binarySample(n){
 const M=new Map(),mask=(1n<<BigInt(n))-1n;
 for(let t=0;t<T;t++)for(let z=rows[t]<<BigInt(n-1);z;z>>=1n){
  const w=z&mask;if(w)M.set(w,(M.get(w)??0n)^(1n<<BigInt(t)));
 }
 const B=new Map();
 for(let y of M.values())while(y){const p=y&-y;if(B.has(p))y^=B.get(p);else{B.set(p,y);break;}}
 return B.size;
}
for(let n=1;n<=65;n++){
 if(binarySample(n)!==Q[n])throw Error(n);
 if(n>=5&&R[n]-Q[n]!==2*Math.ceil(n/2)-2)throw Error("rank deficit");
}
console.log({mod2At64:Q[64],rationalAt64:R[64]});
```
