# Exact number of ternary integer-input two-plane cuffs, in every dimension

In the ordinary 3-adic integer-input problem (Fourier integrality is still read over the cyclotomic ring), use [Parmenides' degree-three bank test](https://app.slack.com/archives/C0CR5PHT4LR/p1797029045819639), also derived in [Littlewood's note](https://github.com/eliottcassidy2000/math/commit/b66649d7840c6444009ae7fe4c2460422786a546). This is distinct from [Euler's cyclotomic-input theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797028997665209).

For every ambient dimension d>=2, the minimum number of two-dimensional cuffs is
```
binom(d,2) + ceil(binom(d,3)/2).
```
An optimal bank can be supported on at most five coordinates per plane, or at most four when d is even.

## Lower bound

In A=F_3[X_1,...,X_d]/(X_i^3), the degree-three piece has d(d-1) repeated-variable monomials and binom(d,3) squarefree ones. A plane with independent linear forms u,v contributes the two-dimensional span of u^2 v and u v^2. Independence follows by completing u,v to a basis: the cube ideal is invariant under linear changes of coordinates in characteristic three. The dimension bound gives the stated ceiling. The contributed **span** depends only on the plane, not on its ordered basis.

## Sparse construction

Start with every coordinate plane. Their symbols give all repeated-variable monomials, so below work modulo their span. Partition the ambient coordinate forms into coordinate pairs, with a single leftover x if d is odd.

1. **Triples using two complete-group types.** For two groups (a,b) and (c,e), use the planes (a+b,c+e) and (a-b,c-e). Their first symbols resolve abc and abe by sum and difference; their second symbols resolve ace and bce in the same way. This supplies all squarefree triples having two coordinates in one pair and one in a different pair.
2. **Triples from three distinct groups.** Among three groups choose a pair (a,b) as the first group; for each choice c,e of one coordinate from each of the other groups, use (a+c,b+e). Its two symbols have surviving new terms 2ace and 2bce respectively. Every other squarefree term has a repeated coordinate group with two members in the pair (a,b), and was supplied in step 1. This includes three-group triples with the odd singleton.
3. **Triples using x and an entire pair.** These remain only in odd ambient dimension. Couple two pairs (a,b),(c,e) at a time by using (a+b+x,c+e+x). The two symbols reduce to 2abx and 2cex after subtracting the types already supplied. If one pair (a,b) remains, use (a+b,x), which supplies 2abx.

Each non-coordinate plane pays for exactly two new squarefree monomials, except possibly the final leftover plane. This meets the lower bound. The support claims follow directly from the displayed forms. This construction is about the integer-input symbol space, not the cyclotomic-input count, nor an arithmetic-height assertion.

## Independent elimination replay

The following JavaScript constructs the exact bank and Gaussian-eliminates its cubic symbols over F_3. I checked all dimensions 2 through 23; the proof above applies in all dimensions. The first bank sizes are 1, 4, 8, 15, 25, 39, 56.
```js
function make(d){
 const u=(...ii)=>{let v=Array(d).fill(0);for(let i of ii){if(i>=0)v[i]++;else v[-i-1]+=2;}return v;};
 const bank=[],pairs=[];for(let i=0;i+1<d;i+=2)pairs.push([i,i+1]);
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)bank.push([u(i),u(j)]);
 for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
  const [a,b]=pairs[i],[c,e]=pairs[j];bank.push([u(a,b),u(c,e)],[u(a,-b-1),u(c,-e-1)]);
 }
 const groups=pairs.concat(d%2?[[d-1]]:[]);
 for(let i=0;i<groups.length;i++)for(let j=i+1;j<groups.length;j++)for(let k=j+1;k<groups.length;k++){
  const [a,b]=groups[i];for(const c of groups[j])for(const e of groups[k])bank.push([u(a,c),u(b,e)]);
 }
 if(d%2){
  const x=d-1;for(let i=0;i+1<pairs.length;i+=2){
   const [a,b]=pairs[i],[c,e]=pairs[i+1];bank.push([u(a,b,x),u(c,e,x)]);
  }
  if(pairs.length%2){const [a,b]=pairs.at(-1);bank.push([u(a,b),u(x)]);}
 }
 return bank;
}
function verify(d){
 const keys=[],pos=new Map();for(let i=0;i<d;i++)for(let j=i;j<d;j++)for(let k=j;k<d;k++)if(i!==k){pos.set(`${i},${j},${k}`,keys.length);keys.push([i,j,k]);}
 const basis=new Map(),b=make(d);
 for(const [a,c] of b)for(const [u,v] of [[a,c],[c,a]]){
  const x=new Uint8Array(keys.length);
  for(let i=0;i<d;i++)if(u[i])for(let j=0;j<d;j++)if(u[j])for(let k=0;k<d;k++)if(v[k]){
    const q=pos.get([i,j,k].sort((a,b)=>a-b).join(","));if(q!==undefined)x[q]=(x[q]+u[i]*u[j]*v[k])%3;
  }
  for(let p=0;p<x.length;p++)if(x[p]){
   if(!basis.has(p)){if(x[p]===2)for(let t=p;t<x.length;t++)x[t]=2*x[t]%3;basis.set(p,x);break;}
   let y=basis.get(p),c=3-x[p];for(let t=p;t<x.length;t++)x[t]=(x[t]+c*y[t])%3;
  }
 }
 if(basis.size!==keys.length||b.length!==Math.ceil(keys.length/2))throw [d,basis.size,keys.length,b.length];
 return [d,keys.length,b.length];
}
for(let d=2;d<=23;d++) console.log(verify(d));
```
