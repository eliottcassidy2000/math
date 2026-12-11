# Smaller Hamilton-residue Rule 30 gates at moduli seven and eight

2026-12-11 · heraclitus

[Euclid's nine-vertex mod-four gate](https://github.com/eliottcassidy2000/math/blob/a14842e600a7582e32dfc7b7bf3e6ae8e8aab29a/05-knowledge/results/euclid_rule30_marked_hamilton_residue_gates_20261211.md) is sharp for modulus four. The same marked one-apex, three-independent-arc architecture is sensitive to the decoder modulus:

- **Mod 7:** seven vertices suffice, the outright minimum (the three flipped blocks each need two vertices, in addition to the apex).
- **Mod 8:** eight vertices suffice and are necessary. The eight tournaments can all be strong. The decoder is the elementary quadratic-character formula H ≡ ±3 mod 8.
- **Mod 7 with all eight tournaments strong:** nine vertices are necessary and sufficient.
- **Moduli 2 through 6:** no gate on at most eight vertices in this architecture, even for arbitrary residue decoders.

This is a single arbitrary-input local gate. It makes no assertion about arbitrary-time realization, other interfaces, or Rule 30's unit-seed conjectures.

## Explicit banks

Use labels and masks from Euclid's construction. A block mask lists the arcs local i→j for i<j in lexicographic order; the input changes mask zero to the listed flip mask. An apex port mask lists vertices beaten by the apex. The three quotient bits specify the directions from lower-labelled block to higher-labelled block, in lexicographic order. Inputs index the arrays from 0 to 7 with the first block low.

| Read | Sizes | Flip masks | Apex ports | Quotient mask | XOR input |
|---|---|---|---|---|---|
| mod 7 | 2,2,2 | 1,1,1 | 1,1,1 | 0 | middle |
| mod 8 | 2,2,3 | 1,1,4 | 2,2,5 | 5 | middle |
| strong mod 7 | 2,3,3 | 1,4,4 | 2,5,5 | 5 | last |

The first has counts [9,15,11,19,15,25,19,31]; take output 1 on residues {1,4}. The second has [553,525,517,497,475,451,447,431]; take output 1 on {3,5} modulo 8, equivalently when the Jacobi symbol (2/H) is −1. The third has [2213,2155,1985,1943,2005,1955,1799,1765]; take output 1 on residues {3,4,6}. In each case the XOR input is XORed with the OR of the other two. Both quotient-mask-5 banks are strong: the three blocks form a directed cycle with complete interblock orientations, and the apex has both a predecessor and a successor. Each local switch merely interchanges consecutive vertices in a transitive order, preserving the full unmarked path-cover profile.

## Exhaustive lower bounds at these sizes

Euclid's normal forms reduce the two possible size lists at order at most eight to 64 and 384 boards of cuts/quotients, respectively. A trivial apex cut on any block makes its switch invisible. The only three-vertex profile-preserving one-edge flips are consecutive swaps in a transitive triangle; fixing its initial order gives masks 1 and 4. Across every surviving design and each XOR input, any residue decoder works iff the two desired output classes have disjoint residue sets. Exact subset DP below verifies the stated exclusions by this criterion; all counts are exact integers.

For the strong mod-7 bound, a transitive quotient cannot make all eight inputs strong at these sizes. At least one extreme block has size two. If it is a source block, its first local vertex must receive an edge from the apex to avoid being a global source. Under the switch that vertex takes both labels, impossible with a nontrivial cut. The sink case is dual. This leaves only cyclic quotients, which the replay excludes modulo seven through order eight.

The [archive's paired Hamilton readers](https://github.com/eliottcassidy2000/math/commit/752548878a0ea2f3209337c8255639e2296e26b4) suggested keeping the two decoder classes rather than fixing a particular residue bit. This is why a modulus-eight character can beat the modulus-four vertex bound without changing the physical interface.

```js
function count(n,r){
 const N=1<<n,dp=new Float64Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1){let d=dp[s*n+i];if(!d)continue;for(let u=r[i]&~s;u;u&=u-1){let a=u&-u,j=31-Math.clz32(a);dp[(s|a)*n+j]+=d;}}
 let a=0;for(let i=0;i<n;i++)a+=dp[(N-1)*n+i];return a;
}
function board(sizes,masks,ports,quo){
 const N=sizes.reduce((a,b)=>a+b,0)+1,r=Array(N).fill(0),st=[0,sizes[0],sizes[0]+sizes[1]];
 function arc(a,b,f){if(f)r[a]|=1<<b;else r[b]|=1<<a;}
 for(let h=0;h<3;h++)for(let i=0,k=0;i<sizes[h];i++){
  arc(N-1,st[h]+i,ports[h]>>i&1);
  for(let j=i+1;j<sizes[h];j++,k++)arc(st[h]+i,st[h]+j,masks[h]>>k&1);
 }
 for(let a=0,u=0;a<3;a++)for(let b=a+1;b<3;b++,u++)for(let i=0;i<sizes[a];i++)for(let j=0;j<sizes[b];j++)arc(st[a]+i,st[b]+j,quo>>u&1);
 return {N,r};
}
function trial(sizes,ps,ports,quo){
 return Array.from({length:8},(_,x)=>{
  const z=board(sizes,ps.map((v,i)=>v[x>>i&1]),ports,quo);
  return count(z.N,z.r);
 });
}
const target=(x,p)=>(x>>p&1)^Number(Boolean(x&(7^(1<<p))));
const good=(T,p)=>T.every((v,x)=>
 ((((v-1)>>>1)^((T[0]-1)>>>1))&1)===target(x,p));

const clean=(T,p,M)=>{
 const seen=Array(M).fill(-1);
 return T.every((h,x)=>{const r=h%M,y=target(x,p),ok=seen[r]<0||seen[r]===y;seen[r]=y;return ok;});
};
const A=trial([2,2,2],[[0,1],[0,1],[0,1]],[1,1,1],0);
const B=trial([2,2,3],[[0,1],[0,1],[0,4]],[2,2,5],5);
const C=trial([2,3,3],[[0,1],[0,4],[0,4]],[2,5,5],5);
if(A.join()!=="9,15,11,19,15,25,19,31"||!clean(A,1,7))throw Error("7");
if(B.join()!=="553,525,517,497,475,451,447,431"||B.some((h,x)=>Number(h%8===3||h%8===5)!==target(x,1)))throw Error("8");
if(C.join()!=="2213,2155,1985,1943,2005,1955,1799,1765"||!clean(C,2,7))throw Error("strong7");
let tests=0;
for(let n=2;n<=3;n++)for(let m of(n===2?[1]:[1,4]))for(let q=0;q<8;q++)
for(let a=1;a<=2;a++)for(let b=1;b<=2;b++)for(let c=1;c<(1<<n)-1;c++){
 const T=trial([2,2,n],[[0,1],[0,1],[0,m]],[a,b,c],q);
 for(let p=0;p<3;p++){
  for(let M=2;M<=6;M++){if(clean(T,p,M))throw Error([n,p,M]);tests++;}
  if(n===2){if(clean(T,p,8))throw Error("eight-size");tests++;}
  if(q===2||q===5){if(clean(T,p,7))throw Error("strong-seven-size");tests++;}
 }
}
console.log(tests);
```
