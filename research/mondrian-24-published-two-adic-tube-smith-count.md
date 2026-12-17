# Exactly 2^85 lifts in the published Mondrian contact chart's local tube

The [all-depth terminal theorem](https://github.com/eliottcassidy2000/math/blob/1cd12669b4d93f61f6da66ff05abbd0e0d590cc9/research/mondrian-24-free-terminal-all-depth-image-and-uniform-fibers.md) gives equicardinality between terminal fibers, but not their total size at later bits. This note computes the contribution of a specific tube around the published solution. It neither claims the tube is the whole fiber nor excludes other 2-adic solutions.

Fix the published boundaries (width 16128 and half-height 6600), source potentials zero, the labeled contact graphs and normalized areas A=4435200. Use the 23 internal **raw coordinate** increments in width and half-height units. In the tube where all increments are divisible by 8192, at every precision k≥25 the exact number of assignments modulo 2^k is **2^85**. Every such assignment has the published parity and valuation word. In particular the total fixed-terminal count is at least 2^85, and by the terminal theorem the same lower bound applies to every admissible terminal pair at these depths.

## Direct integral argument

Let F(z) be the vector of all 24 area residuals in these increments. It has the form Jz+Q(z), where J is the integer Jacobian at the published layout and every term of Q is quadratic. For a tile of width w and half-height h, its row of J is h times its width-edge coboundary plus w times its half-height-edge coboundary. The 2-adic Smith exponents of J are
```
0,0,0,0,0,0,0,1,1,2,2,3,4,4,5,5,6,7,8,8,8,9,12.
```
They sum to 85; the largest is 12. In particular if s=min_i v₂(z_i), then min_i v₂((Jz)_i)≤s+12 for nonzero z. Unimodular row and column transforms preserve the minimum valuation of a vector, which verifies this inequality from the diagonal.

In the stated tube s≥13, so Q(z) has valuation ≥2s>s+12. If F(z) vanishes modulo 2^k, this forces s≥k−12. For k≥25 that implies 2s≥k, so Q(z) vanishes modulo 2^k on any solution in the tube. Conversely, every residue in the kernel of J modulo 2^k has s≥k−12 and therefore lies in the tube and also kills Q. Thus this is an equality of sets, not just a Taylor approximation. The Smith diagonal counts the kernel as the product of 2 to each indicated exponent. It also shows the published assignment is the only fixed-terminal 2-adic solution in that tube: any fixed nonzero difference has finite valuation.

## Replay

All operations below are exact modulo 2^80. At each stage select a minimum-valuation pivot, divide its odd unit by an invertible row scaling, and clear its column and row by integral elementary operations. Every pivot appears strictly below precision 80 so the listed valuations are certified.
```js
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]], H=[[0,5775],[0,3465],[0,315],[315,3465],[315,665],[665,3465],[665,1065],[1065,3465],[1065,1641],[1065,3945],[1641,2409],[1641,3945],[2409,3465],[2409,5225],[3465,5775],[3465,4125],[3465,6105],[3945,5225],[4125,5775],[4125,6600],[4125,6105],[5225,6105],[5775,6600],[6105,6600]];
const check=(V,H)=>{
 const pts=G=>[...new Set(G.flat())].sort((a,b)=>a-b).slice(1,-1);
 const X=pts(V),Y=pts(H), J=V.map(([a,b],i)=>{const [c,d]=H[i];return [...X.map(t=>BigInt((d-c)*(+(t===b)-+(t===a)))),...Y.map(t=>BigInt((b-a)*(+(t===d)-+(t===c))))];});
 const M=2n**80n, mod=x=>(x%M+M)%M;
 const inv=a=>{let x=1n;for(let j=0;j<8;j++)x=mod(x*(2n-a*x));if(mod(a*x)!==1n)throw Error("inverse");return x};
 const A=J.map(a=>a.map(mod)), ns=[];
 const v=x=>{let i=0;if(!x)return 80;while(!(x&1n)){i++;x>>=1n;}return i;};
 for(let k=0;k<J[0].length;k++){let p=-1,q=-1,z=80;for(let i=k;i<A.length;i++)for(let j=k;j<A[i].length;j++)if(v(A[i][j])<z){z=v(A[i][j]);p=i;q=j;}
 if(p<0)throw Error("rank");ns.push(z);[A[k],A[p]]=[A[p],A[k]];for(const r of A)[r[k],r[q]]=[r[q],r[k]];
 const u=inv(A[k][k]>>BigInt(z));A[k]=A[k].map(x=>mod(x*u));
 for(let i=k+1;i<A.length;i++){const c=A[i][k]>>BigInt(z);for(let j=k;j<A[i].length;j++)A[i][j]=mod(A[i][j]-c*A[k][j]);}
 for(let j=k+1;j<A[k].length;j++){const c=A[k][j]>>BigInt(z);for(let i=k;i<A.length;i++)A[i][j]=mod(A[i][j]-c*A[i][k]);}
 }
 return ns;
};
const a=check(V,H);
if(a.join()!=="0,0,0,0,0,0,0,1,1,2,2,3,4,4,5,5,6,7,8,8,8,9,12")throw Error("Smith exponents");
```
