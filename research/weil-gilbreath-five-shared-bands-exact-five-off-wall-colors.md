# The five Gilbreath shared-source bands need exactly five off-wall colors

Keep exactly the entry data, caps, and independent band model of the [nine-color certificate](https://github.com/eliottcassidy2000/math/blob/85b47652c6b2a9558030254bfdf5b06db94ec1a9/research/gilbreath-five-shared-bands-nine-off-wall-colors.md). The previous bank was inclusion-minimal, not minimum. The exact minimum is **five** when the named entry high bits are fixed and each additional query is one off-wall cell residue:

| Modulus | Entry depth | Minimum | One optimal color bank (relative row, column) |
|---:|---:|---:|:---|
| 32 | 0 | 1 | (1,1) |
| 16 | 5 | 2 | (6,3), (8,1) |
| 8 | 24 | 2 | (2,1), (1,2) |
| 4 | 45 | 0 | none |
| 2 | 55 | 0 | none |

The reduction comes entirely from finding a different pair of sites for mod 16, not from deleting individually redundant reads in the old certificate.

## Proof and scope

For each band, every legal entry word has the given low residues; unspecified high bits can be either zero or one, and named high bits are fixed at zero as in the source. Fold exact integer absolute differences with shared entries. A bad completion has a positive high bit in some later wall cell in the band. Its discrepancy support is the set of all legal off-wall observations that would rule it out.

At mod 32, entry mask 2 gives a bad completion without any later read. At mod 16 the four legal bad masks 2176, 8832, 1664 and 3968 have discrepancy supports with empty intersection, so no one observed cell suffices. At mod 8 the same argument uses 1044, 580, 8260, 514 and 34. These short certificates rule out **every** single read, not only reads in the chosen bank. To prove attainment, append the entry cells one at a time and propagate the newly determined diagonal, as in the original verifier; reject branches only on the named colors. The replay exhausts this finite tree without a bad completion for the banks above. The last two bands use no observations after entry.

The five optima add because the certificates make independent claims from the separately given entry data; no cross-band transfer or alternative entry read is allowed in this count. There is no two-level signed contraction in the replay: each gate uses the literal absolute difference. This only certifies these measured finite bands, with their supplied caps and entry residues. It neither derives those data from prime structure nor proves Gilbreath.

```js

const K=8192,L=85000,sv=new Uint8Array(L),p=[];
for(let n=2;n<L&&p.length<K+2;n++)if(!sv[n]){p.push(n);if(n*n<L)for(let m=n*n;m<L;m+=n)sv[m]=1;}
if(p.at(-1)!==84053)throw Error("primes");
const rows=[Int16Array.from({length:K},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=0;t<64;t++)rows.push(rows[t].slice(1).map((x,i)=>Math.abs(rows[t][i]-x)));

const banks=[[32,0,5,[0,2],[[1,1]],[2]],[16,5,24,[0,3],[[7,2],[4,8],[4,5],[3,9],[2,10],[1,11]],[128,384,2688,7552,6528,5504]],[8,24,45,[0,3],[[2,1],[1,2]],[2,4]]];
function diff(M,s,t,mask){let row=rows[s].slice(0,t-s+1).map((v,i)=>v%M+M*((mask>>i)&1));const out=[];let hot=false;
for(let j=1;j<=t-s;j++){row=row.slice(1).map((v,i)=>Math.abs(row[i]-v));hot||=row[0]>=M;for(let i=1;i<row.length;i++)if(row[i]%M!==rows[s+j][i]%M)out.push(j*32+i);}
if(!hot)throw Error("not hot");return out;}

function adversary(M,s,t,R,colors){
 const n=t-s+1,lo=rows[s].slice(0,n).map(v=>v%M),is=new Uint8Array(n*n),known=new Set(R);
 for(const v of colors){const j=v>>5,i=v&31;is[j*n+i]=1;}
 const diag=Array.from({length:n},()=>new Int16Array(n));
 function go(i,hot,mask){
  if(i===n)return hot?mask:-1;
  for(let b=0;b<=(known.has(i)?0:1);b++){
   const a=diag[i];a[0]=lo[i]+M*b;let ok=true;
   for(let j=1;j<=i;j++){a[j]=Math.abs(diag[i-1][j-1]-a[j-1]);if(is[j*n+i-j]&&a[j]%M!==rows[s+j][i-j]%M){ok=false;break;}}
   if(ok){const w=go(i+1,hot||(i&&a[i]>=M),mask|(b<<i));if(w>=0)return w;}
  }
  return -1;
 }
 return go(0,false,0);
}

const cert=[
 [32,0,5,[0,2],[33],[2]],
 [16,5,24,[0,3],[195,257],[2176,8832,1664,3968]],
 [8,24,45,[0,3],[65,34],[1044,580,8260,514,34]],
 [4,45,55,[0,2],[],[]],
 [2,55,64,[0,2,4,6],[],[]]
];
for(const [M,s,t,R,q,W] of cert){
 if(R.some(i=>rows[s][i]>=M))throw Error("entry");
 if(adversary(M,s,t,R,q)!==-1)throw Error("upper "+M);
 if(!W.length)continue;
 const supports=W.map(x=>{
  if(R.some(i=>(x>>i)&1))throw Error("illegal witness");
  return diff(M,s,t,x);
 });
 if(q.length===2&&supports.reduce((a,b)=>a.filter(i=>b.includes(i))).length)throw Error("lower "+M);
}

console.log("five total colors, verified");
```
