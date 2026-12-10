# Sparse BCH encoders at distances 9 through 14

These one-chain certificates extend Euler's planted-chain/Newton selector. The replay verifies distance **9/10 at every degree 10–16**, distance **11/12 at every degree 13–16**, and distance **13/14 at degree 13**. Euler's two-chain certificates additionally cover smaller degrees. In particular distance 10 reaches length 65,536 and rank 65,471; distance 12 reaches the same length at rank 65,455; distance 14 reaches length 8,192 and rank 8,113.

Set $N=2^s-1$, $d=2t+1$. The certificate polynomial $f$ has $d$ taps. Its zeros are exactly the Frobenius closures of exponents $1,3,\ldots,2t-1$ over the primitive element $\alpha$. Thus the code spanned by the shifts has dimension $N$ minus the zero count. Consecutive root conditions at $1,\ldots,d-1$ prohibit lower weights by Vandermonde, and $f$ supplies equality. Each position is in exactly $d$ shifts before selecting a basis.

For parity extension the replay verifies that $g=(1+X^h)f$ has just $d+1$ taps. The step $h$ is coprime to $N$, so the extra factor adds only the root $1$, and these shifts span the even subcode. Hall's theorem matches the $d$ slots of $f$ to distinct shifts of $g$ hitting them (the full bipartite incidence graph is regular). Omit those shifts. The relations on all the shifts project surjectively onto any $d$ omitted indices: after extending scalars, the relations are Fourier characters at the zero exponents of $g$, and $0,\ldots,d-1$ give an invertible Vandermonde submatrix there. Thus the non-omitted shifts still span. Adding $f$ with a new parity bit of one uses only the freed incidences. Exact distance and maximum output load are both $d+1$. The classical cyclic distance argument goes back to [Bose–Ray-Chaudhuri](https://www.sciencedirect.com/science/article/pii/S0019995860902874); the planted overlaps and rank-safe omissions preserve sparsity.

Each tuple is [t, field degree, binary field polynomial, step, taps]. The verifier checks all roots and overlaps.

```js
const data = [[4,10,1033,35,[0,9,35,70,105,140,686,745,936]],[4,11,2053,5,[0,5,10,15,20,664,1534,1828,1832]],[4,12,4179,1,[0,1,2,3,4,373,992,1430,3836]],[4,13,8219,285,[0,285,312,570,855,1140,2341,2475,7105]],[4,14,16427,5,[0,5,10,15,20,6595,7686,8308,12267]],[4,15,32771,127,[0,127,254,381,508,6795,7216,11118,24855]],[4,16,69643,101,[0,101,202,303,404,4877,47034,55164,63806]],[5,13,8219,159,[0,159,318,477,636,795,2556,3065,6203,6254,6630]],[5,14,16427,379,[0,379,758,1137,1516,1895,1901,9173,9253,14299,15548]],[5,15,32771,863,[0,863,1218,1726,2589,3452,4315,5879,14273,28411,30871]],[5,16,69643,1511,[0,600,1511,3022,4533,6044,6583,7555,30902,32079,57562]],[6,13,8219,53,[0,53,106,159,212,265,318,2132,3018,5268,5452,5528,6574]]];
const assert = x => { if(!x) throw Error("certificate failed"); };
function gcd(a,b){ while(b) [a,b]=[b,a%b]; return a; }
for (const [t,s,P,h,taps] of data) {
  const Q=1<<s, N=Q-1, powers=[], seen=new Set();
  let x=1;
  for(let j=0;j<N;j++) {
    assert(!seen.has(x)); seen.add(x); powers.push(x);
    x <<= 1; if(x&Q) x ^= P;
  }
  assert(x===1 && gcd(h,N)===1);
  assert(new Set(taps).size===2*t+1 && taps.length===2*t+1);
  const want=new Set(), ext=new Set(taps);
  for(let k=1;k<2*t;k+=2) {
    let j=k;
    while(!want.has(j)){ want.add(j); j=j*2%N; }
  }
  assert(!want.has(0));
  for (let j=0;j<N;j++)
    assert((taps.reduce((a,b)=>a^powers[(b*j)%N],0)===0)===want.has(j));
  for (const a of taps) {
    const b=(a+h)%N;
    if(ext.has(b)) ext.delete(b); else ext.add(b);
  }
  assert(ext.size===2*t+2);
  console.log({s,t,n:N,k:N-want.size,odd:2*t+1,even:ext.size});
}
```
