# Both first double-square joins lift to the depth-64 corridor

On the original pin-12 shortcut corridor (no 111 and no strict descent through step 64, above the original floor), exactly **9,365** parity words survive. **All 9,365** occur on the same integral (5,13) double-chord ray, independently of any finite ternary seed refinement. **None** occurs with the (12,13) pair, because its landing-12 square already forces either a drop at step 15 or 111 at parity positions 15–17. This is about squares of seed plus landing, not square rival sources.

In particular both [Ramanujan length-71 overlaps](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md) lift inside the depth-64 corridor to infinitely many positive seeds, with inverse lengths (71,65) and (71,70). The coarse lower bound through 70 still applies. Their previously displayed finer Pell subfamilies missed the corridor; the underlying two ternary cylinders do not. The [coarse-branch length-75 witnesses](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md) for (12,13) cannot lift to this narrower corridor.

## Root register and simultaneous marks

Use the positive [Fermat representative](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md), D=125995, X odd and Y=80β, where β is the landing-13 root. Set F=H·3^28/8192, with H=15290200741155840000000 the [full base period](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md). This still preserves every odd-place mark: the cited orders away from 2 have at most one factor 2, F has three, and 3^28 takes care of the extra ternary precision. One may raise the power of 3 to retain any finite refinement. The reduction kernel in the 3-adic quadratic ring gains only factors of 3.

Write U^F=A+B√D. Exact powering gives A≡129 mod 256 and B≡16 mod 32. Squaring adds one to v₂(B); odd powers preserve it by expansion. At every nonzero power the scalar difference has valuation 2v₂(B)−1, by norm 1 and A≡1 mod 4. With X odd and 16 dividing Y, the difference in Y is therefore dominated by B·X. After division by 80 the valuation of β_j−β_i is exactly v₂(j−i). Thus every dyadic phase of the root β occurs. The seed relation 27875x+44143=8192β² turns this full root register into the square image, not a full arbitrary seed register.

## Counting and explicit powers

A prefix of length j with o odds has slope 3^o/2^j. With slope below one, its constant numerator is at most 2^(j−o)(3^o−2^o), attained by putting all the odd steps last. Over j≤64 its non-drop threshold is below 60,800,243, far below the original seed floor. Hence admissibility is exactly slope above one at every positive prefix and no run of three ones. The recurrence on (j,o,terminal run length) counts words from the fixed 13-bit pin. Each extra seed bit flips the next parity, so this counts distinct seed addresses. For (5,13) the exact count with a square at landing 13 follows by splitting β² into even valuation with unit 1 mod 8, or zero at current precision. All 9,365 come from odd β and x≡23547 mod 65536. For (12,13), the landing-12 chord is even on pin 12, so its square condition is 10657x+13349=16384t². If t is even, x≡7163 mod 65536 and the first drop is at step 15. If t is odd, x≡89083 mod 131072 and the word is 11011011010110111. Neither can extend to the original corridor. This is the [two-case first-exit distinction](https://github.com/eliottcassidy2000/math/blob/9dd71fc19f31dece1e4144aec84865785e14e661/research/heraclitus-collatz-pin12-landing12-alone-sharp-first-exit.md); insisting on no drop through step 15 leaves only the odd case.

Use common x-address 3473561777924103163 mod 2^64, giving word 1101101101011011011011011011001101101101101011011011011010110101. On the same integral norm representative set exponent 203925+Ht+Fn. The exact (t,n) are (21304698158659,1296073911645242) and (5937922742800,1848629055689786). The replay verifies both the shared dyadic word and the distinct v residues 693064755647 and 7208444259323 mod 3^28. The inverse words and strict smaller-height inequalities hold on those entire ternary cylinders by Ramanujan's replay. Adding a joint modular period gives arbitrarily large seeds, preserving the norm and every finite mark.

The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggests switching to the first responsive coordinate. [Rotated-grid scans](https://github.com/eliottcassidy2000/math/commit/445185d36e48e2abdefb8653b31439fa667f0380) give the direction-change analogy; [binary-form orientations](https://github.com/eliottcassidy2000/math/commit/d5d2b15a500910dd924a53a1d09aabc828951723) warn against detaching the square from its actual norm point; [singular lifts](https://github.com/eliottcassidy2000/math/commit/3b90917de8f40ab811f29ad7623dcce8c546ca93) motivate lifting the responsive root before squaring. These are bounded fresh-join witnesses, not a universal descent proof.

```js
const mod=(x,m)=>(x%m+m)%m;
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}

const certs=[
["5,13",5,113n,85n,203925n,21257640n,[18008697289626458961461397250n,50734763773610780517650785n]],
["12,13",12,10657n,13349n,1068347n,2657205n,[45991060386863781512450716977387766531572181309216776207189169907525956747788357664143593316656017140481071148038850n,9434165888624350955170217413382745570217630487843381141690389894308537629217100720263346519278448945597607631815n]]
];
{
const x=3473561777924103163n, D=125995n,U=unit(D),H=15290200741155840000000n,F=(H/8192n)*3n**28n;
const [,,,,k,,point]=certs[0],T=1n<<51n,M=T*16n;
const C=mod((27875n*x+44143n)/8192n,T);let roots=[0n];for(let d=1n;d<=51n;d++){const q=1n<<d;roots=roots.flatMap(a=>[a,a+q/2n]).filter(a=>mod(a*a-C,q)===0n);}
const R=80n*roots[0],u=pow(U,F,D,M),q=3n**28n;
function setup(t){const e=k+H*t,z=mul(point,pow(U,e,D,M),D,M);let n=0n,v=z,b=u;for(let i=0n;i<51n;i++){const p=1n<<(5n+i);if(mod(v[1]-R,p)){n+=1n<<i;v=mul(v,b,D,M);if(mod(v[1]-R,p))throw Error("digit");}b=mul(b,b,D,M);}return [e,n,v[1]];}

const qrs=[[693064755647n,21304698158659n,1296073911645242n],[7208444259323n,5937922742800n,1848629055689786n]];
const S=8192n*3n**14n,W=S*3n**28n,x0=1019n+512n*3n**14n*12n;
const Z=27875n**2n*80n*113n*W*(1n<<64n);
if (point[0]**2n-D*point[1]**2n!==-2281206375n)throw Error("norm");
for(const [r,t,n] of qrs){
 const [a,b]=mul(point,pow(U,k+H*t+F*n,D,Z),D,Z);
 if(a%27875n||b%80n)throw Error("square root divisibility");
 const s0=32n*(a/27875n)**2n-85n;
 if(s0%113n)throw Error("integral seed");
 const s=s0/113n;
 if(mod(s-x0-S*r,W)||mod(s-x,1n<<64n))throw Error("marks not simultaneous");
 if(setup(t)[1]!==n)throw Error("bit lift");
}
}
{

function inv(a,m){let x=1n;for(let i=0;i<8;i++)x=mod(x*(2n-a*x),m);return x;}
const p2=n=>1n<<BigInt(n);
const p3=n=>3n**BigInt(n);
const seed=1019n+512n*3n**14n*12n, H=64;
let cutoff=0n;
for(let j=1;j<=H;j++)for(let o=0;o<=j;o++)if(p3(o)<p2(j)){const v=(p2(j-o)*(p3(o)-p2(o)))/(p2(j)-p3(o));if(v>cutoff)cutoff=v;}
function read(n,k){let o=0,r=0;for(let j=1;j<=k;j++){if(n&1n){o++;r++;n=(3n*n+1n)/2n;}else{r=0;n/=2n;}if(r===3||p3(o)<=p2(j))return null;}return [k,o,r];}
const memo=new Map;
function ways(j,o,r){if(j===H)return 1n;let k=[j,o,r].join();if(!memo.has(k))memo.set(k,(p3(o)>p2(j+1)?ways(j+1,o,0):0n)+(r<2&&p3(o+1)>p2(j+1)?ways(j+1,o+1,r+1):0n));return memo.get(k);}
function count(x,k){const z=read(x,k);return z?ways(...z):0n;}
function cylinder(a,b,m,s,k){const M=p2(k);return mod((s*m-b)*inv(a,M),M);}
const V=[];
for(let e=0;2*e<51;e++){const j=Math.min(H,16+2*e),x=cylinder(27875n,44143n,8192n,p2(2*e),j);V.push([e,j,x,count(x,j)]);}
const zero=cylinder(27875n,44143n,8192n,0n,64);
const y=cylinder(10657n,13349n,16384n,1n,17);
const out=[cutoff,count(seed%8192n,13),V.reduce((a,r)=>a+r[3],count(zero,H)),y,count(y,17)];
const even12=cylinder(10657n,13349n,16384n,0n,16);
if (even12!==7163n||read(even12,14)===null||read(even12,15)!==null)throw Error("even half-root exit");
if(out.join()!=="60800242,9365,9365,89083,0"||read(3473561777924103163n,64)===null)throw Error("count or witness");
}
```
