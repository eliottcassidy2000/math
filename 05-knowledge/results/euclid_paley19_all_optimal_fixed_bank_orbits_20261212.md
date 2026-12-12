# All optimal fixed Paley(19) banks, up to dilation

This refines the [exact Paley(19) minimum-size law](https://github.com/eliottcassidy2000/math/commit/97a5df178b56e108bda9d1c581d69dbff0589a41): the optimum is rigid up to dilation once D≥2. Demand D means at least D genuine opposite nonzero signs for each pair of squared addresses, counting repeated offsets. A paid-lie budget e gives D=2e+1; zeros remain free adversarial erasures.

Index nonzero squared offsets by the powers of 4 modulo 19. The coordinate list is (1,4,16,7,9,17,11,6,5). If D=3m+r, the entire optimum is as follows, with rotation of the listed weights representing dilation.

| Case | Optimal labeled banks | One representative (add m to every coordinate) |
|---|---:|---|
| r=0, D>0 | 1 | (0,0,0,0,0,0,0,0,0) |
| r=1, m≥1 | 9 | (0,0,0,1,1,0,0,1,1) |
| r=2 | 9 | (0,0,1,1,1,1,1,1,1) |

At D=1 the minimum has size five and there are 63 labeled banks, forming seven dilation classes. An optimal bank at D=1 has no repeated offset, because no set of at most four coordinates hits all the pair supports.

The hard supports are the translates of {0,2,4} and {0,3,6}. The other pair-support orbits have representatives {0,1,3,5}, {0,1,2,3,4}, {0,1,2,5,6}; some supports can occur with multiplicity. For r=0 at the orbit lower bound 3D, every hard support is tight. Subtracting two adjacent-by-2 hard equations gives w_i=w_(i+6), and the other orbit gives 3w_i=D, hence uniformity.

For r>0, consider the possible total 3D+1. The three residue-class sums of w modulo 3 are D,D,D+1 in some order. In the {0,2,4} orbit put e_i=w_i+w_(i+2)+w_(i+4)−D. Summing over each of the three index residues modulo 3 counts all nine coordinates once, so e has exactly one unit at one coordinate of each residue class and is zero elsewhere. There are 27 choices for e and three choices for the enlarged residue of the weights. Subtracting consecutive hard equations gives
```
w_(i+6) = w_i + e_(i+2) − e_i.
```
The recurrence and the three residue sums recover the weights uniquely over Q. Thus 81 short cases suffice for every demand class, not an optimization whose search grows with D.

The replay below checks all supports, recovers exactly nine integral residual vectors for each nonzero residue, and checks that they form the single stated orbit. Adding m increments all three-offset readings by 3m; larger supports only become easier. The r=1 residual family fails at m=0 only on a size-five support, but works at m=1. For D=1 the replay checks all 126 four-subsets fail and 63 five-subsets work.

```js
const V=Array.from({length:9},(_,i)=>4**i%19), L=[0,...V], Q=new Set(V);
const chi=x=>{x=(x+19)%19;return x===0?0:Q.has(x)?1:-1;};
const S=[];for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)
 S.push(V.flatMap((z,k)=>chi(z-L[i])*chi(z-L[j])===-1?[k]:[]));
const can=w=>Array.from({length:9},(_,i)=>w.slice(i).concat(w.slice(0,i)).join("")).sort()[0];
const good=(w,D)=>S.every(A=>A.reduce((v,i)=>v+w[i],0)>=D);
for(const r of [1,2]){
 const banks=[];
 for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let j=0;j<3;j++){
  const e=Array(9).fill(0),w=Array(9).fill(0); e[3*a]=e[1+3*b]=e[2+3*c]=1;
  for(let i=0;i<3;i++){
   const k=(i+6)%9,l=(k+6)%9,p=e[(i+2)%9]-e[i],q=e[(k+2)%9]-e[k];
   w[i]=(r+Number(i===j)-2*p-q)/3; w[k]=w[i]+p; w[l]=w[k]+q;
  }
  if(w.some(x=>!Number.isInteger(x)))continue;
  if(w.some((x,i)=>x+w[(i+2)%9]+w[(i+4)%9]!==r+e[i]))throw Error("hard");
  banks.push(w);
 }
 const expected=r===1?"000110011":"001111111";
 if(banks.length!==9||new Set(banks.map(w=>w.join())).size!==9||banks.some(w=>can(w)!==expected))throw Error("orbit");
 if(banks.some(w=>good(w,r)!==(r===2)||!good(w.map(x=>x+1),r+3)))throw Error("easy");
}
let c4=0,c5=0;const classes=new Set;
for(let m=0;m<512;m++){
 const w=Array.from({length:9},(_,i)=>m>>i&1), size=w.reduce((a,b)=>a+b,0);
 if(!good(w,1))continue;
 if(size===4)c4++;
 if(size===5){c5++;classes.add(can(w));}
}
if(c4!==0||c5!==63||classes.size!==7)throw Error("D=1");
```
