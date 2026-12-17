# Three Pell digit labels lift at degree 312, not 351

On the [unsigned 8,191 clock](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md), the three possible chord-root values mod 125 are 20, 45, and 95. Write p=8191 and use the unsigned input s=4X²−2N (affine in the seed). Every lift mod p² of every s residue on the 195-point board actually occurs on the marked orbit, as proved in the [degree-351 lift of the original five trace values](https://github.com/eliottcassidy2000/math/blob/e1b6da93e45e34fb4214fe61109d72dc256b7dd7/research/ramanujan-collatz-8191-square-sharp-trace-lift-degree-351.md).

If the new polynomial takes one exact value mod p² per digit and those three outputs must **remain distinct mod p**, the least possible degree is **312**. At this degree, after fixing the first two output residues to 0 and 1, the third must be **7797 mod p**. If outputs need only be **distinct mod p²**, the sharp degree drops to **117**: the outputs can be 0, p, and 7797p. These degrees measure polynomials in a single unsigned input, not arbitrary circuits or any added access to a further five-adic digit.

## Exact interpolation and the lower bounds

For each of the three labels let K_i be its indicator polynomial on the board, with degree <195. Let H_i be its Hermite indicator, taking the same values and with first derivative zero at every board point, degree <390. The standard formulas use ℓ_x(s)=M(s)/((s−x)M′(x)), where M is the monic board polynomial. Sum ℓ_x over the marked group for K_i; sum (1−2ℓ'_x(x)(s−x))ℓ_x(s)² for H_i. The interpolation is unique by divisibility by M or M², respectively.

The exact coefficient checks are:
```
                          group 20   group 45   group 95
[s^156] K_i                   458       7983       7941
[s^351] H_i                  2763       4647        781
```
All three ordinary indicators have degree 156; all three Hermite indicators have degree 351. Up to adding a constant and multiplying by a nonzero scalar, any nonconstant vector of residue labels either uses only the third indicator (first two residues equal), or combines the second indicator with t times the third. In both rows of the table the unique cancellation of the leading coefficient is t=7797. At this t the degrees are precisely 117 for K and 312 for H, with leading coefficients 1498 and 1421 respectively. This also shows that **every** nonconstant board labelling by the three prescribed digit groups needs ordinary degree at least 117 even if two outputs coincide.

All inputs in each mod-p fiber occur. For a polynomial F over Z/p², the identity F(s+pz)=F(s)+pzF′(s) mod p² makes vanishing derivative of the reduction on the board necessary. If its labels are distinct mod p, its reduction must therefore be the applicable Hermite interpolant modulo M². No representative of smaller degree than that interpolant is possible. For existence lift the degree-312 Hermite coefficients to integers, then correct the error in the desired output at each of the 195 mod-p input representatives by adding p times an ordinary interpolant of degree ≤194. The derivative condition transports the correction to every lift of each representative.

Without the mod-p distinctness requirement, the ordinary degree-117 polynomial times p gives the three stated outputs, independent of the input lift. Conversely any F of degree <117 would have constant reduction on the board by the ordinary lower bound, hence globally constant reduction because its degree is <195. Subtract that constant and divide by p; the resulting mod-p polynomial would have to distinguish the digits with degree <117, impossible. This verifies the cheaper result without a hidden derivative or label convention.

## Exact replay

The board is the 195 distinct pairs (unsigned s residue, digit label) from the [degree-39 trace replay](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md), with labels 0,1,2 for the root values 20,45,95. The following interpolates and verifies the degree certificates over the indicated prime field.

```js
const S=[[2891,2],[3230,0],[6050,1],[1649,1],[2955,0],[4464,2],[3128,0],[3160,1],[5391,1],[4533,0],[1342,2],[749,0],[8088,1],[6353,1],[1426,0],[4350,2],[6076,0],[2792,1],[4437,1],[1256,0],[4071,2],[4330,0],[7991,1],[315,1],[2099,0],[4382,2],[6298,0],[1290,1],[2649,1],[872,0],[3310,2],[6211,0],[5816,1],[2874,1],[2383,0],[2599,2],[2988,0],[4181,1],[2091,1],[2340,0],[4995,2],[5540,0],[1490,1],[6953,1],[2280,0],[5622,2],[1891,0],[5544,1],[3682,1],[6824,0],[4927,2],[178,0],[3635,1],[6524,1],[7846,0],[6608,2],[865,0],[947,1],[4376,1],[627,0],[106,2],[7969,0],[1364,1],[488,1],[2046,0],[8102,2],[1864,0],[1029,1],[1063,1],[2337,0],[6707,2],[184,0],[487,1],[3454,1],[6528,0],[7115,2],[1261,0],[253,1],[6583,1],[5967,0],[838,2],[7744,0],[2786,1],[4137,1],[4134,0],[3467,2],[8108,0],[7266,1],[6208,1],[2544,0],[3512,2],[7629,0],[1759,1],[869,1],[4884,0],[7746,2],[6475,0],[6716,1],[2185,1],[2946,0],[5980,2],[1511,0],[1725,1],[6548,1],[4284,0],[7811,2],[446,0],[5175,1],[7349,1],[6599,0],[3414,2],[1345,0],[1184,1],[7197,1],[4291,0],[5566,2],[4457,0],[2113,1],[5239,1],[7472,0],[3064,2],[6553,0],[1805,1],[7839,1],[4732,0],[2668,2],[1289,0],[6507,1],[5877,1],[5052,0],[5389,2],[3097,0],[1112,1],[5479,1],[2899,0],[5211,2],[4879,0],[4544,1],[7537,1],[5321,0],[7925,2],[6181,0],[8041,1],[3446,1],[798,0],[3003,2],[2562,0],[2613,1],[7808,1],[2801,0],[653,2],[3944,0],[1125,1],[1668,1],[3548,0],[297,2],[2455,0],[5142,1],[4673,1],[2435,0],[5326,2],[3696,0],[3850,1],[3132,1],[2862,0],[7803,2],[3692,0],[2285,1],[7743,1],[1567,0],[3576,2],[2205,0],[1526,1],[2080,1],[7503,0],[7346,2],[4955,0],[1463,1],[5503,1],[5267,0],[5889,2],[3556,0],[2443,1],[4619,1],[1064,0],[6710,2],[773,0],[5439,1],[4167,1],[2832,0],[5417,2],[7124,0],[320,1],[1826,1],[1093,0]];
const p=8191,pmod=x=>(x%p+p)%p;
function iv(x){let z=1,n=p-2;for(x=pmod(x);n;n>>=1,x=x*x%p)if(n&1)z=z*x%p;return z;}
function mulP(A,B){let Q=Array(A.length+B.length-1).fill(0);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)Q[i+j]=(Q[i+j]+A[i]*B[j])%p;return Q;}
function at(F,x){let a=0;for(let i=F.length-1;i>=0;i--)a=(a*x+F[i])%p;return a;}
const der=F=>F.slice(1).map((x,i)=>x*(i+1)%p);
const trim=A=>{while(A.length>1&&!A.at(-1))A.pop();return A;};
function hermite(S){let B=[1];for(let [x] of S)B=mulP(B,[pmod(-x),1]);
 const D=der(B), H=[Array(390).fill(0),Array(390).fill(0),Array(390).fill(0)];
 for(let [x,label] of S){let Q=Array(195);Q[194]=1;for(let j=193;j>=0;j--)Q[j]=(B[j+1]+x*Q[j+1])%p;
  let u=iv(at(Q,x)),z=2*at(der(Q),x)*u%p;
  let G=mulP(mulP(Q,Q),[(1+z*x)%p,pmod(-z)]),A=H[label];
  for(let j=0;j<G.length;j++)A[j]=(A[j]+G[j]*u*u)%p;
 }return H.map(trim);
}

if(S.length!==195||new Set(S.map(r=>r[0])).size!==195)throw Error("board");
const H=hermite(S),K=[Array(195).fill(0),Array(195).fill(0),Array(195).fill(0)];
let M=[1];for(let [x] of S)M=mulP(M,[pmod(-x),1]);
for(let [x,d] of S){
 let q=Array(195);q[194]=1;for(let j=193;j>=0;j--)q[j]=(M[j+1]+x*q[j+1])%p;let z=iv(at(q,x));
 for(let j=0;j<195;j++)K[d][j]=(K[d][j]+z*q[j])%p;
}
K.forEach(trim);
if(H.map(A=>[A.length-1,A.at(-1)].join()).join("/")!=="351,2763/351,4647/351,781"||
   K.map(A=>[A.length-1,A.at(-1)].join()).join("/")!=="156,458/156,7983/156,7941")throw Error("leading coefficients");
const t=7797,B=trim(Array.from({length:390},(_,i)=>pmod((H[1][i]??0)+t*(H[2][i]??0)))),
      G=trim(Array.from({length:195},(_,i)=>pmod((K[1][i]??0)+t*(K[2][i]??0))));
if(B.length!==313||B.at(-1)!==1421||G.length!==118||G.at(-1)!==1498)throw Error("next degree");
for(const [x,d] of S)if(at(B,x)!==[0,1,t][d]||at(G,x)!==[0,1,t][d]||at(der(B),x)!==0)throw Error("board interpolation");
console.log([t,B.length-1,G.length-1]);
```
