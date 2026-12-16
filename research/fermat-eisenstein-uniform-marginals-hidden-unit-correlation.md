# Uniform local orientation counts do not imply a uniform common unit

Work in the [active sign chart at composite inert index 55](https://github.com/eliottcassidy2000/math/blob/fc40de7c8d418936247bce3a7382716f868ebed7/research/fermat-eisenstein-inert-prime-powers-and-common-unit-gluing.md). The orientation group is C₂×C₄×C₃. The first two coordinates are the separate local obstructions at 5 and 11; the third compares their required unit. The [index-eleven TV result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/117f80d3b1964279490ee46fdac0314784d3db9b/sources/eisenstein-index-eleven-exact-total-variation-after-orientation-freezes.md) does not see this gluing coordinate.

## Concrete factors

For t_q=π/barπ mod q, use t_5³ for the C₂ coordinate, t_11³ for C₄ (generator from 1+3ω), and the sum of the exponents of ω in t_5² and t_11⁴ for C₃. The last map kills a common cube-root unit, which contributes 2+1=0 mod 3. Together the three maps have kernel exactly that diagonal μ₃: after the first two reads vanish, t_5,t_11 are both cube roots, and the last read vanishes iff they are the same. The maps therefore identify the 24-element quotient.

| Split factor | Generator π | Step (x,y,h) |
|---:|---|---|
| 7 | 3+2ω | (1,1,0) |
| 97 | 11+3ω | (1,0,0) |
| 181 | 15+11ω | (0,0,1) |
| 19 | 5+3ω | (0,1,1) |
| 61 | 9+4ω | (0,3,1) |

The orientation positions for each factor of exponent e are independently uniform in {0,…,e}; all coordinates are increments from the all-conjugate base. Translation changes none of the total-variation statements.

**Blind but repairable.** The bank 7³·97 is exactly uniform on the eight separate local pairs and deterministic on the hidden C₃ coordinate. Its TV distance from uniform on the joint group is 2/3. One factor 181² fills exactly the missing three classes without changing a single visible marginal.

**Uniform in both projections, still not joint.** The bank 19³·61²·97 is uniform both on the eight separate local pairs (jointly, not just one at a time) and on the hidden C₃. But there are only 20 occupied joint classes and TV is exactly 1/6. The table for either C₂ value has row index h and column index y:

    1  1  0  2
    1  1  1  1
    1  1  2  0

The margins are uniform but four joint classes have no witnesses. In Fourier terms, the 19 factor kills the pure C₄ modes, the 61 factor kills the pure C₃ modes, and the 97 factor kills reads nontrivial on C₂. A character primitive on both C₄ and C₃ still sees two steps of order twelve. Neither four nor three orientations can kill this mixed mode. Thus even adding the full marginal histogram of the correcting-unit disagreement does not replace its joint distribution with the local residue tests.

These are orientation experiments on actual split factor banks. They do not claim the displayed products occur as shifted norms on a prescribed 7/349 depth rail. To use the group-algebra test for such a rail one still needs the bare norm identity and the base obstruction.

```js
const mod=(a,q)=>(a%q+q)%q;
const mul=([a,b],[c,d],q)=>[mod(a*c-b*d,q),mod(a*d+b*c-b*d,q)];
function pow(a,e,q){let x=[1,0];while(e--)x=mul(x,a,q);return x;}
function quotient(pi,l,q){let i=1;while(i*l%q!==1)i++;return mul(pi,pi,q).map(x=>x*i%q);}
const root4=pow(quotient([1,3],7,11),3,11);
const exp=(x,g,n,q)=>Array.from({length:n},(_,i)=>i).find(i=>pow(g,i,q).join()===x.join());
function coords(pi,l){
 const [a,b]=pi;if(a*a-a*b+b*b!==l)throw Error("norm");
 const t=quotient(pi,l,5),s=quotient(pi,l,11);
 return [exp(pow(t,3,5),[4,0],2,5),exp(pow(s,3,11),root4,4,11),
   (exp(pow(t,2,5),[0,1],3,5)+exp(pow(s,4,11),[0,1],3,11))%3];
}
const vals=[[7,[3,2]],[97,[11,3]],[181,[15,11]],[19,[5,3]],[61,[9,4]]].map(([l,p])=>coords(p,l));
if(vals.map(x=>x.join()).join(";")!=="1,1,0;1,0,0;0,0,1;0,1,1;0,3,1")throw Error("factor classes");
function law(spec){
 let D=new Map([["0,0,0",1]]);
 for(const [c,n]of spec){const E=new Map();for(const [s,m]of D){
   const a=s.split(",").map(Number);
   for(let j=0;j<n;j++){const k=a.map((x,i)=>mod(x+j*c[i],[2,4,3][i])).join();E.set(k,(E.get(k)||0)+m);}
 }D=E;}return D;
}
const first=law([[vals[0],4],[vals[1],2]]);
if(first.size!==8||[...first].some(([k,v])=>!k.endsWith(",0")||v!==1))throw Error("invisible component");
const full=law([[vals[0],4],[vals[1],2],[vals[2],3]]);
if(full.size!==24||[...full.values()].some(v=>v!==1))throw Error("repair");
const both=law([[vals[3],4],[vals[4],3],[vals[1],2]]);
const joint=Array.from({length:3},(_,h)=>Array.from({length:4},(_,y)=>both.get([0,y,h].join())||0));
if(joint.map(a=>a.join()).join(";")!=="1,1,0,2;1,1,1,1;1,1,2,0"||both.size!==20)throw Error("mixed classes");
```
