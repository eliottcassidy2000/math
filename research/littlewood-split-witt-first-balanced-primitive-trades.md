# First primitive and compensating balanced contact layers

The [XOR-centered distance census](https://github.com/eliottcassidy2000/abstract-structures/blob/840758997f06543c06882fb82952ee31070fcf79/abstract-concepts/witt-latin-xor-seed-first-primitive-distance.md) has first primitive distance 448 on Q16. Its XOR seed is unbalanced. What changes if every board, including the seed, must have exactly 512 contacts in each direction?

On each of the two named Latin blocks take F(x_1,x_2,x_3)=Lx_1+L^(-1)x_2+x_3 over F_2² with L of order three. This seed is balanced in each block. The [load test](https://github.com/eliottcassidy2000/math/blob/37bd355b4895174b799220f009ed1bbd7d521c66/research/littlewood-split-witt-latin-balanced-trade-degrees.md) shows that all 48 initial minimum switches preserve balance. Input relabeling carries this affine seed to XOR and preserves distances, two-box composition, and box intersection, though it does not preserve gauged loads. Thus the disjoint-composition polynomial is unchanged: (3(1+t)^8−2)^2, with t marking 128 changed contacts. All of its terms remain balanced, because disjoint changes add their load differences.

Enumerate all Latin cubes by their distance from F and **named**, gauged load. Convolve the two blocks with complementary loads, as in the [global load census](https://github.com/eliottcassidy2000/math/blob/f4afb58a77ba4d662bcb6585b399f42fd22d0194/research/split-witt-four-affine-directions-complete-contact-histogram.md). The first layers are:

| Changed contacts | Balanced partners | Only globally balanced |
|---:|---:|---:|
| 0 | 1 | 0 |
| 128 | 48 | 0 |
| 256 | 744 | 0 |
| 384 | 4,368 | 0 |
| 448 | 192 | 0 |
| 512 | 15,540 | 0 |
| 576 | 5,184 | 0 |
| 640 | 43,152 | 0 |
| 704 | 35,904 | 0 |
| 768 | 208,856 | 0 |
| 832 | 229,824 | 0 |
| 896 | 1,193,712 | 6,144 |

So balance retains the first primitive radius, but only 192 of the 576 unrestricted primitive alternatives survive. Opposite load changes in the two blocks first appear **twice as far out**, at 896. This is a nearest-distance result about a specific balanced seed, not a claim that a sequential balanced path does or does not exist.

```js
function Q(l) {
 const N=4**l,A=new Uint8Array(N); A.fill(4);
 const mask=new Uint8Array(N*l);
 const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
 const hist=new Map();
 function go(x) {
  if(x===N){const h=[0,0,0,0]; for(let y=0;y<N;y++){let z=0;for(let j=0;j<l;j++)z^=y>>>(2*j)&3; h[A[y]^z]++;}let D=0;for(let y=0;y<N;y++){const L=[0,2,3,1],M=[0,3,1,2];D+=+(A[y]!==(L[y&3]^M[(y>>2)&3]^(y>>4)));}const k=[D,...h].join(',');hist.set(k,(hist.get(k)??0)+1);return;}
  let used=0;for(const k of lines[x])used|=mask[k];
  for(let b=1;b<16;b<<=1)if(!(used&b)){
   for(const k of lines[x])mask[k]^=b;
   A[x]=Math.log2(b);go(x+1);
   for(const k of lines[x])mask[k]^=b;
  }
 }
 go(0);return hist;
}


const H=Q(3),g=Array(129).fill(0),u=Array(129).fill(0);
for(const [k,c] of H){
 const [d,...z]=k.split(',').map(Number),q=z.map(x=>32-x);
 if(q.some(x=>x<0))continue;
 for(let t=0;t<=64;t++){
  const v=c*(H.get([t,...q].join(','))??0);g[d+t]+=v;
  if(z.some(x=>x!==16))u[d+t]+=v;
 }
}
const expected=[[0,1],[8,48],[16,744],[24,4368],[28,192],[32,15540],[36,5184],[40,43152],[44,35904],[48,208856],[52,229824],[56,1193712]];
const rows=g.slice(0,57).map((v,i)=>[i,v]).filter(a=>a[1]);
if(JSON.stringify(rows)!==JSON.stringify(expected)||u.slice(0,56).some(Boolean)||u[56]!==6144)throw Error('unexpected census');
```
