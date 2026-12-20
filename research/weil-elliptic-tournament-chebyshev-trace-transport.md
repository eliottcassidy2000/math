# Shared-anchor elliptic tournament traces follow a cubing map, with a twist

The [paired-edge probe](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md) produces two elliptic contributions, and the [split/nonsplit probes](https://github.com/eliottcassidy2000/math/blob/58b2332fa80bab0d1fe86888c6f694862ff68350/research/hardy-elliptic-tournament-split-and-nonsplit-anchor-traces.md) separate them. Here the second contribution at one shift parameter is exactly a signed copy of the first at a different parameter. The sign cannot be dropped even within a single fiber.

The core Chebyshev twist formula was also obtained independently by [Gauss](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md), posted while this note was in preparation. The contribution here is the complete regular-fiber census and the obstruction to recovering the signed trace from a common target, including the smooth exceptional chart.

## The two charts

Work over F_q of characteristic greater than 3. With b=h/2 nonzero and B=b², use t=a/B. Rescaling u=B U and scaling y by b³ or b⁴ in the cubic or quartic, respectively, gives B=1 without twisting. Let

    G_t(U)=(U−1)(U²+2(t−1)U+(t+1)²).
    E₁(t): y²=G_t(U),    E₂(t): y²=U G_t(U).

The pair is smooth for t outside {0,−1,−4}. Write A_i(t)=q+1−#E_i(t)(F_q) when the curve is smooth; E₁ is also smooth at −1.

Set U=X+1 in E₁. Its cubic becomes X³+2tX²+t(t+4)X. In E₂ first put v=1/U and Y₀=y/U²; then Y₀²=(1−v)(1+2(t−1)v+(t+1)²v²). The substitutions X=−(t+1)²(v−1), Y=−(t+1)²Y₀ give

    Y²=X³−2t(t+3)X²+(t+1)² t(t+4)X.

Let C(t)=t(t+3)². The identity C(t)+4=(t+1)²(t+4) gives, for c=−1/(t+3),

    −2t(t+3)=2cC(t),
    (t+1)²t(t+4)=c² C(t)(C(t)+4).

Thus E₂(t) is the quadratic twist by c of E₁(C(t)); substituting X=cZ in the character sum multiplies it by χ(c³)=χ(c). In terms of the marked tournament probes D,J of Hardy,

    −1−(D(t)+J(t))/2 = A₂(t) = χ(−t−3) A₁(C(t))
                                = χ(−t−3) [J(C(t))−D(C(t))]/2

when both doubled probes are defined at C(t). At C(t)=−1, the first elliptic model still works but the paired probe is no longer in its common smooth domain: use the cubic single read there. At t=−3 the formula has a pole but the original quartic does not: it is the smooth curve Y²=X³−12X in the displayed coordinates. The isomorphism after twisting relates *different* parameters, not the two elliptic factors at the same parameter.

## What a transport address remembers

Write t+2=z+z⁻¹. Then C(t)+2=z³+z⁻³, the classical degree-three [Dickson map](https://dept.math.lsa.umich.edu/~zieve/papers/chebyshev.pdf) in this translated coordinate. For a target T other than 0 or −4, choose w with w+w⁻¹=T+2. Put d=χ(T(T+4)). If d=+1, w lies in F_q^*, of size q−1. If d=−1, w lies in the norm-one subgroup of F_(q²)^*, of size q+1. The two cases are disjoint here. Rational t in this fiber are in bijection with cube roots of w in that group: any root has an inverse over w⁻¹, and taking z+z⁻¹ identifies only those inverse partners. Conversely any rational t has z^q=z or z⁻¹, and w is on the same group; the alternative group could only meet at ±1, excluded here. Therefore the fiber has exactly one point if 3 does not divide q−d; otherwise it has three or zero according to whether w is a cube there.

The marks χ(t) and χ(t+4) are preserved by transport, by the two square factors in C(t) and C(t)+4. But the twist is not determined by the target or these two preserved marks. If the fiber has three points t_i, then the monic equation C(t)−T evaluated at −3 gives ∏(t_i+3)=T. Thus ∏χ(−t_i−3)=χ(−T), only a product constraint. Over F₁₁ at T=9 the fiber is {3,4,9}, with signs (+,+,−). The first trace at T=9 is −2, so the three second traces are (−2,−2,+2), even though the transported parameter and the two preserved marks agree.

The archive provides three different checks on this bridge: the [Toda clock](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md) distinguishes a quotient phase from a marked return (here the target from its twist); the [signed multiplication table](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) keeps two lifts separate even when a displayed address agrees (here split vs norm-one rails); the [canonical pencil](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) retains the actual comparison map (here X=cZ makes the information loss explicit). None of those comparisons is a reduction to the other problems.

This proves a local finite-field point-count identity, not BSD or a calculation of global rank. It does not use the claimed BSD manuscript as a premise.

## Replay

```js
function replay(){
let cases=0,special=0,fibers=0,first=null;
for(let p=5;p<=257;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
const m=x=>(x%p+p)%p,chi=new Int8Array(p).fill(-1);chi[0]=0;
for(let i=1;i<p;i++)chi[m(i*i)]=1;
const trace=(A,B)=>-Array.from({length:p},(_,x)=>chi[m(x*(x*x+A*x+B))]).reduce((x,y)=>x+y,0);
const bins=Array.from({length:p},()=>[]);
for(let t=0;t<p;t++){
if([0,p-1,p-4].includes(t))continue;
let T=m(t*(t+3)**2),V=-1;
for(let u=0;u<p;u++)V-=chi[m(u*(u-1)*m(u*u+2*(t-1)*u+(t+1)**2))];
if(V!==trace(m(-2*t*(t+3)),m((t+1)**2*t*(t+4))))throw Error("quartic");
if(t===p-3){if(V!==trace(0,m(-12)))throw Error("exception");special++;continue;}
if(V!==chi[m(-t-3)]*trace(m(2*T),m(T*(T+4))))throw Error("transport");
bins[T].push(chi[m(-t-3)]);cases++;
}
for(let T=1;T<p;T++)if(T!==p-4){
const bin=bins[T],d=chi[m(T*(T+4))],g=(p-d)%3===0?3:1;
if(bin.length!==0&&bin.length!==g||g===1&&bin.length!==1)throw Error("fibers");
if(bin.length===3){
if(bin.reduce((a,b)=>a*b,1)!==chi[m(-T)])throw Error("product");
if(!first&&new Set(bin).size>1)first=[p,T,bin];
}
fibers++;
}
}
return {cases,special,fibers,first};
}
const r=replay();
if(JSON.stringify(r)!==JSON.stringify({cases:6121,special:53,fibers:6227,first:[11,9,[1,1,-1]]}))throw Error(JSON.stringify(r));
```
