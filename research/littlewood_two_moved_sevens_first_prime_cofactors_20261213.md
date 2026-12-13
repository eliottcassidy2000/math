# The first prime cofactors from two moved seven-orbits

This extends [Euler's mixed-orbit gap and distinguishing-vertex certificate](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524). A rotational witness means a tournament with a specified automorphism of order seven and H(T)=7p for prime p. In the range 11≤p<2,916,837, the witnesses with **at least two moved seven-orbits** have exactly two. The only possible prime quotients in that range are **2,158,693 and 2,163,467**. Both occur on 14 vertices; all extensions in that range have nothing but transitive ordinal padding outside the two-orbit module. These are upper (7p) witnesses; we do not assert independent tournaments with H=p.

## 1. Three orbits are excluded far above the initial cubic bound

Put an undirected edge between two moved orbits if their seam is mixed. If this graph has c components, there are c independently commuting rotations: rotate simultaneously each orbit within one component, fix all other vertices. Cross-component arcs are uniform, and contacts with fixed vertices are also uniform. This group has order 7^c and acts freely on directed Hamilton paths (a fixed ordered list fixes every site). For p≠7 this forces c=1, hence a mixed pair whenever two orbits move.

For disjoint vertex blocks X and Y, H(X∪Y)≥H(X)H(Y). To see this, merge each selected pair of Hamilton lists by comparing their current heads and taking the head that beats the other. Its successor in its own list and the other head are both valid next steps. The merged restrictions recover the selected lists. Induct on the number of blocks, taking singleton blocks for any unused vertices. With three or more moved orbits, use the mixed pair as a single block. Its H is at least 4,698,337 by the 288-menu census, and each other seven-orbit contributes at least 175. In particular H≥822,208,975. The key improvement is forcing the presence of a mixed pair *before* multiplying block counts.

## 2. A single cyclic visit forces at least sixteen times the pair count

Now suppose there are exactly two moved orbits and H<20,417,859. Euler's minimum for a distinguishing fixed vertex is 20,417,859; the same merge inequality implies none can occur below it. So the pair U is a module and can be contracted to one marked site. Any vertex of a nonsingleton strongly connected tournament lies in a directed triangle: otherwise all arcs between its in-neighbors and out-neighbors point from in to out, preventing its out-neighbors from ever reaching it inside the SCC.

If the contracted mark lies in a directed triangle, take just U and those two other sites. Its ordinary Hamilton count is 3H(U)+P_2(U): the mark may occur in each of three cyclic shifts as one run, or split into two runs with the outside pair between. Each of the 13 cuts in each Hamilton list of U is a distinct ordered two-path cover, since concatenation recovers the parent and the length of the first part recovers the cut. Hence H(T)≥16H(U)≥75,173,392, contradicting our range. This lower bound uses no new computation.

The contracted core is therefore a singleton SCC of the quotient. The SCCs are an ordinal sum and the full count factors as H(U) times the ordinary Hamilton counts of the other SCCs. Since 7 divides H(U), H(U)/7≥671,191, and p is prime, every other SCC contributes exactly one; by induced monotonicity with a directed triangle, this means only transitive padding. So in the entire requested range the bare pair census settles the prime question.

## 3. Replay

Place the two orbits on Z/7. A seam mask s lists which differences x give A_i→B_(i+x). Scaling labels together lets the first core be a carousel or Paley; keep all eight masks for the second core. Independently shifting the origins reduces nonconstant seam masks to necklaces. This is Euler's 288-case coverage; menu counts below need not be isomorphism counts. Trial division gives the full bare-prime support (including beyond the extension cutoff):
 
| Bare prime p | Number of reduced menus |
|---:|---:|
| 2,158,693 | 4 |
| 2,163,467 | 6 |
| 3,513,421 | 8 |
| 3,520,009 | 8 |
| 3,550,843 | 2 |
 
The first two H are 15,110,851 and 15,144,269. Literal menus are respectively D_A={6,5,4}, D_B={1,5,4}, s=9 and both Paley cores with s=3. An initial one-orbit [carousel prime construction](https://github.com/eliottcassidy2000/math/commit/6c27f07ef1598d787e385318fde1f218d682c717) does not address whether the new p values themselves have H=p.

```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Int32Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const isPrime=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
const out=new Map();let tables=0,min=Infinity;
for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s)){
  tables++;const h=H(A[a],A[b],s,0);min=Math.min(min,h);
  if(h%7)throw Error("rotation");
  const p=h/7;
  if(isPrime(p))out.set(p,(out.get(p)??0)+1);
}
const pairs=[...out].sort((a,b)=>a[0]-b[0]);
if(tables!==288 || min!==4698337 || JSON.stringify(pairs)!=="[[2158693,4],[2163467,6],[3513421,8],[3520009,8],[3550843,2]]")throw Error("census");
if(H([6,5,4],[1,5,4],9,0)!==15110851 || H([1,2,4],[1,2,4],3,0)!==15144269)throw Error("literal");

console.log("Verified all 288 bare menus, five bare prime quotients, and both first literal witnesses.");
```
