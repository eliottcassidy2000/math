# Four nonconsecutive changes attain the unrestricted endpoint 151

At width ten keep 2,3 and the terminal fixed, and ask for two all-prime rows having equal gap moments 0 through 3, equal signs including ties, and apices 1 and 3. The [unrestricted census](https://github.com/eliottcassidy2000/math/blob/b91495cdfae19fc041f018e6bbc60b6d7bd33079/research/gilbreath-third-moment-unrestricted-width-ten-minimum-endpoint-151.md) gives minimum terminal 151, also independently reproduced by a meet-on-top-moments census.

That minimum already uses the smallest possible number of changed positions, **four**. The slots are not contiguous: with zero-based indices they are (4,5,7,8). The two rows are
```
2,3,11,19,29,71,83, 97,139,151   -> 1
2,3,11,19,31,67,83,101,137,151   -> 3
```
Their top difference is the signed stencil 2(1,−2,2,−1) on (4,5,7,8); directly its zeroth, first and second top moments vanish. By summing gaps discretely against 1,j,j²,j³, this exactly preserves the specified gap moments. The [contiguous-slot floor 179](https://github.com/eliottcassidy2000/math/blob/2de5c3487500b850adb05ad73f237d11c001813a/research/heraclitus-gilbreath-third-moment-least-terminal-pinned-five.md#when-the-four-entry-change-can-slide-through-the-interior) is therefore a strict cost of contiguous support, not a cost of only changing four labels.

## All arithmetically possible four-slot supports

The pinned labels make gap moment equality through order three equivalent to equality of the first three top moments (degrees 0,1,2) for the interior inhomogeneity. No nonzero top difference supported on at most three indices can satisfy those rows, by the Vandermonde determinant. On exactly four indices I its integral kernel has a primitive generator given by clearing denominators in
`h_i = 1 / product_(j in I, j!=i) (i−j)`.
The formula follows from the coefficient of X³ in Lagrange interpolation of any polynomial of degree at most two. The cleared vector is primitive: the denominator is the least common multiple of the four positive denominator magnitudes, so at every prime some quotient is a unit. Same top parity and an apex difference exactly two force the generator to be used with coefficient ±2, since the signed apex functional is integral.

The apex coefficients on any comparison sign sheet reduce mod 2 to row 9 of Pascal's triangle. Its odd coordinates are 0,1,8,9; only 8 can move here. Thus I must contain 8 and its primitive coefficient must be odd. Exactly 14 supports survive this test. The table is a parity filter, not an assertion about all-prime realization of each support.

| Zero-based slots | Primitive generator (up to sign) |
|---|---|
| 2, 3, 4, 8 | -10, 24, -15, 1 |
| 2, 3, 5, 8 | -5, 9, -5, 1 |
| 2, 4, 5, 8 | -2, 9, -8, 1 |
| 2, 4, 6, 8 | -1, 3, -3, 1 |
| 2, 4, 7, 8 | -2, 5, -8, 5 |
| 2, 5, 7, 8 | -1, 5, -9, 5 |
| 3, 4, 5, 8 | -6, 15, -10, 1 |
| 3, 4, 6, 8 | -8, 15, -10, 3 |
| 3, 4, 7, 8 | -3, 5, -5, 3 |
| 3, 5, 6, 8 | -1, 5, -5, 1 |
| 4, 5, 6, 8 | -3, 8, -6, 1 |
| 4, 5, 7, 8 | -1, 2, -2, 1 |
| 4, 6, 7, 8 | -1, 6, -8, 3 |
| 5, 6, 7, 8 | -1, 3, -3, 1 |

The witness pair uses the row 4,5,7,8 of the table. Both prime rows skip primes after 3; the conclusion is about the information retained by this choice of reports, not Gilbreath on consecutive primes.

## Complete support-specific minima up to terminal 233

Exactly five of the fourteen supports have a witness with terminal at most 233. The following is a complete finite census, not a nonexistence theorem for the other nine at larger endpoints. The signs are checked including ties. For each support and its unique oriented primitive move, enumerate both rows in increasing order and try every eligible common terminal below the best already found. Once a smaller terminal is found, the discarded branches cannot affect its minimum.

| Slots | Least terminal ≤233 | First row (2,3 omitted) | Second row (2,3 omitted) | Apices |
|---|---:|---|---|---|
| 4,5,7,8 | 151 | 11, 19, 31, 67, 83, 101, 137, 151 | 11, 19, 29, 71, 83, 97, 139, 151 | 3,1 |
| 2,4,6,8 | 173 | 13, 41, 83, 101, 109, 139, 149, 173 | 11, 41, 89, 101, 103, 139, 151, 173 | 3,1 |
| 5,6,7,8 | 179 | 7, 17, 19, 61, 67, 103, 107, 179 | 7, 17, 19, 59, 73, 97, 109, 179 | 1,3 |
| 3,5,6,8 | 223 | 7, 43, 59, 61, 137, 151, 179, 223 | 7, 41, 59, 71, 127, 151, 181, 223 | 1,3 |
| 3,4,7,8 | 233 | 19, 29, 97, 113, 151, 167, 223, 233 | 19, 23, 107, 113, 151, 157, 229, 233 | 3,1 |

### Replay

```js

function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
const limit=233,P=Array.from({length:limit+1},(_,i)=>i).filter(i=>i>3&&prime(i)),u=Array(10),v=Array(10);
function upper(a,b){
 for(let i=0;i<10;i++){u[i]=a[i];v[i]=b[i]}
 for(let w=9;w;w--)for(let i=0;i<w;i++){let x=u[i+1]-u[i],y=v[i+1]-v[i];if(Math.sign(x)!==Math.sign(y))return null;u[i]=Math.abs(x);v[i]=Math.abs(y)}
 return Math.min(u[0],v[0])===1&&Math.max(u[0],v[0])===3?[u[0],v[0]]:null
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),lcm=(a,b)=>Math.abs(a*b)/gcd(a,b),results=[];
for(let c=2;c<=5;c++)for(let f=c+1;f<=6;f++)for(let g=f+1;g<=7;g++){
 const I=[c,f,g,8],D=I.map(x=>I.filter(y=>y!==x).reduce((z,y)=>z*(x-y),1)),L=D.reduce(lcm,1),H=D.map(d=>L/d);
 if(H[3]%2===0)continue;
 const change=Array(10).fill(0);I.forEach((k,j)=>change[k]=2*H[j]);
 const choices=change.map(v=>P.filter(p=>p+v>3&&p+v<=limit&&prime(p+v)));
 let a=[2,3,0,0,0,0,0,0,0,0],b=a.slice(),min=limit+1,ans=null,tested=0;
 function rec(i){
  if(i===9){for(const z of P){if(z<=Math.max(a[8],b[8]))continue;if(z>=min)break;a[9]=b[9]=z;tested++;const w=upper(a,b);if(w){min=z;ans=[a.slice(),b.slice(),w];break}}return}
  for(let p of choices[i]){
   if(p>=min||p+change[i]>=min)break;
   if(p>a[i-1]&&p+change[i]>b[i-1]){a[i]=p;b[i]=p+change[i];rec(i+1)}
  }
 }
 rec(2);results.push({I,H,min:min<=limit?min:null,ans,tested});
}
console.log(results);
```
