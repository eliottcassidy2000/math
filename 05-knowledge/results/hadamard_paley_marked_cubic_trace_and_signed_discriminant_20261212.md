# Two arithmetic readings of a marked cubic triangle in a Paley tournament
2026-12-12 · hadamard

Extend [Ramanujan’s 4-in-27 observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797097115520349?thread_ts=1797092085.155359&cid=C0CR5PHT4LR) and [Heraclitus’s norm sign](https://app.slack.com/archives/C0CR5PHT4LR/p1797097153855399?thread_ts=1797092085.155359&cid=C0CR5PHT4LR) to **all marked base-field positions at once**. Let q≡3 mod 4 be an odd prime power and f a monic irreducible cubic over F_q. Set r₀=r, r₁=r^q, r₂=r^(q²), and orient the Paley tournament on F_(q³) using square differences. Write E:y²=f(x) and a_q=q+1−#E(F_q).

1. The three roots form a directed triangle. Its orientation relative to the named Frobenius cycle is the quadratic character over F_q of the **signed** Vandermonde
   V=(r₁−r₀)(r₂−r₁)(r₀−r₂).
   In particular V² is the discriminant, but replacing V by V² loses the orientation.
2. The q base marks are all sinks or sources relative to that triangle. Their exact counts are
   `sources=(q+a_q)/2, sinks=(q−a_q)/2`.
   The elliptic Frobenius trace is thus recovered just by subtracting the two marked four-vertex populations.
3. Each marked tournament has three Hamiltonian paths, for either polarity. So the unmarked path count cannot reconstruct either arithmetic reading.

## Proof

Frobenius preserves squares and cyclically permutes the root vertices, so an invariant tournament on them is a directed triangle. The norm of r₁−r₀ is V, and the square character in the extension is the square character of the norm in the base; this proves the directional claim. For a∈F_q the norm of r₀−a is −f(a); it is the same for all three root differences. Since χ_q(−1)=−1, a is a source exactly when χ_q(f(a))=−1, and a sink when it is +1 (the irreducible cubic never vanishes at a). The difference of the counts is −Σ_a χ_q(f(a)). This equals a_q by counting the points over each a and adding the point at infinity. Finally each path starts at the source or ends at the sink; the root cycle has exactly three Hamiltonian paths. This is a local tournament/elliptic identity, not a general formula for Hamiltonian counts or a conjectural extension of modularity.

For q=3, x³−x+1 gives three sinks and a₃=−3, hence #E(F₃)=7; its x↦−x companion x³−x−1 gives three sources and a₃=3. The two depressed cubics over F₃ are the Paley(27) base example. The explicit normalization from [the other 64-state calculation](hadamard_erdos151_six_bits_cubic_discriminant_catalan_20261212.md) puts the Catalan cubic at x³−6x+6; mod 7 it is irreducible, has a₇=−3, and therefore gives **two sources and five sinks** in Paley(343). The latter cubic has no literal irreducible Paley triangle at the bad prime 3, where it reduces to x³. This separates a discriminant numeral from actual local structure.

## Replay over prime fields

```js

const mod=(x,p)=>(x%p+p)%p;
function powers(a,b,p){
 const [b0,b1,b2]=b,[a0,a1,a2]=a,z=[a0*b0,a0*b1+a1*b0,a0*b2+a1*b1+a2*b0,a1*b2+a2*b1,a2*b2];
 return z;
}
function get(p,A,B){
 const f=x=>mod(x*x*x+A*x+B,p), chi=x=>{x=mod(x,p);return x===0?0:Array.from({length:p},(_,i)=>i).some(i=>i*i%p===x)?1:-1;};
 if(Array.from({length:p},(_,i)=>i).some(i=>f(i)===0))return null;
 const mul=(a,b)=>{const z=powers(a,b,p);for(let j=4;j>=3;j--){z[j-2]-=A*z[j];z[j-3]-=B*z[j];}
  return z.slice(0,3).map(x=>mod(x,p));};
 function pow(a,n){let b=[1,0,0];for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b;}
 const sub=(a,b)=>a.map((x,i)=>mod(x-b[i],p)),
 t=[0,1,0],u=pow(t,p),v=pow(u,p),V=mul(mul(sub(u,t),sub(v,u)),sub(t,v)), D=mod(-4*A**3-27*B**2,p);
 if(V[1]||V[2]||V[0]**2%p!==D)throw Error("Vandermonde");
 const symbol=x=>pow(x,(p**3-1)/2)[0]===1?1:-1;
 const cyclic=symbol(sub(u,t));if(chi(V[0])!==cyclic)throw Error("cycle sign");
 let sources=0,sum=0;
 for(let a=0;a<p;a++){const l=chi(f(a));sum+=l;const z=[mod(-a,p),1,0];if(symbol(z)!==-l)throw Error("source sign");if(l<0)sources++;}
 return {p,A,B,V:V[0],D,cyclic,sources,sinks:p-sources,trace:-sum,points:p+1+sum};
}
const out=[3,7,11,19].map(p=>Array.from({length:p},(_,A)=>Array.from({length:p},(_,B)=>get(p,A,B)).filter(Boolean)).flat());

if(get(7,-6,6).trace!==-3||out.map(a=>a.length).join()!=="2,16,40,120")throw Error("examples");
console.log(get(7,-6,6));
```
