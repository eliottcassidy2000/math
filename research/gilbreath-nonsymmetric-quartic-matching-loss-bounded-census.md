# Nonsymmetric quartic common-matching loss: exact bounded census

The [unbounded symmetric result](https://github.com/eliottcassidy2000/math/blob/0fb5b5e15f77344300393ab944f5be6033429022/research/hardy-gilbreath-symmetric-quartic-sharp-common-matching-loss.md) found minimum 2,500. Among nonsymmetric integer quartets with equal first three moments and **each quartet's internal span at most 185**, the exact minimum is **1,568,000**. A primitive minimizer is (0,9,18,31) versus (3,4,21,30). The row-LCM product is 280,052,640,000, and the best of the 24 matching products is 178,605. The census finds 1,306 unordered centered-shape collisions with integral mean alignment, counting scaled copies; ten attain the minimum, from one primitive pair up to reflection, exchange and translation. This provides an unbounded upper witness but no unbounded lower bound.

Normalize each quartet to (0,b,c,d). The centered moments of the tuple 4x−Σx, along with Σx mod 4, characterize the equality of the first three raw moments under integral mean alignment. Skip symmetric shapes d=b+c. No asymmetric shape can share the centered moments with a symmetric one: vanishing centered third power sum for four zero-sum sites forces symmetry (it is proportional to the product of the three pair sums involving the first site). The census then directly computes each row LCM and all matching products, using exact integers for the final products. It is a root-list result, not a strict comparison-tape or actual-prime test.

```js
console.log(((cap)=>{
let map=new Map,best=null,out=[],sym=0,ns=0;
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
for(let d=3;d<=cap;d++)for(let c=2;c<d;c++)for(let b=1;b<c;b++){
 if(d===b+c)continue;
 const A=[0,b,c,d], s=b+c+d, X=A.map(v=>4*v-s),k=[s%4,X.reduce((i,j)=>i+j*j,0),X.reduce((i,j)=>i+j*j*j,0)].join(",");
 const xs=map.get(k);
 if(!xs){map.set(k,[A]);continue}
 for(const B of xs){
   const z=(s-B[1]-B[2]-B[3])/4,C=B.map(i=>i+z),D=A.map(x=>C.map(y=>Math.abs(x-y)));ns++;
   const L=D.reduce((n,q)=>n*BigInt(q.reduce(lcm)),1n);
   let P=0n;
   for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(j!==i)for(let k=0;k<4;k++)if(k!==i&&k!==j){const l=6-i-j-k;{const p=BigInt(D[0][i]*D[1][j]*D[2][k]*D[3][l]);if(p>P)P=p}}
   const q=L/P;
   if(best===null||q<best){out=[];best=q}if(q===best)out.push([A,C,D,L.toString(),P.toString()]);
 }
 xs.push(A)
}
return {cap,best:best?.toString(),out:out.slice(0,8),count:out.length,ns};
})(185))
```
