# Repricing the named Collatz reset: 16k+22h≥315m

Under the ordinary Collatz cycle hypotheses in [the source-priced reset theorem](https://github.com/eliottcassidy2000/math/blob/de938308d8604d725cb2a5433424df6fe40c6114/research/collatz-square-mark-source-priced-reset-45-55-812.md), the same exact graph gives

    16k+22h ≥ 315m.

On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md) the fraction of actual square-sum marks is below **16.149%**. This improves 16.278%, with no deleted edges or extra modulus. The inequalities were selected by varying the two prices and checking them against the source-specific fallback costs. No sharpness claim about the prices is needed.

## Reset check

Retain g on each cheap edge of the published reset-24 graph, so its data are [source,destination,n,g], with n the ordinary move count. Charge 16g+22(n−g)−315. On a fallback, the source exponent is A in {2,4,…,16}, or ≥18 for the wildcard. Every fallback has g≥4, g+h≥24 and h≥A+g−1. The exact minimum of 16g+22h on each class is, in order,

    462, 468, 474, 480, 486, 492, 498, 504, 526.

For fixed g choose h=max(24−g,A+g−1); the charge decreases as long as the first term dominates, and increases after the second takes over. The deferred 12+successor transition costs at least 16·8+22·31=810 and represents two marks, so its slack is 180 and its source exponent is 2. The potential minima below are sufficient for all these inequalities.

## Exact replay

Construct G as in the source-priced note, then run:

```js
function chk(G,a,b,p){const {N,E}=G,d=new Int32Array(N);const caps=Array.from({length:9},(_,i)=>{let A=2*i+2,m=Infinity;for(let g=4;g<=25;g++){const h=Math.max(24-g,A+g-1);m=Math.min(m,a*g+b*h);}return m-p;});const Q=8*a+31*b-2*p;for(let t=0;t<24;t++){let ch=false;for(const [i,j,n,g] of E){const z=d[i]+a*g+b*(n-g)-p;if(z<d[j]){d[j]=z;ch=true;}}let f=0;for(let i=0;i<N;i++)f=Math.min(f,d[i]+caps[Math.floor(i/1265)],i<1265?d[i]+Q:0);if(f<0){return null;}if(!ch)return d;}return null;}
const d=chk(G,16,22,315), args=[462,468,474,480,486,492,498,504,526];
if(!d||G.N!==10121||G.E.length!==170415)throw Error("graph or potential");
const minima=Array.from({length:9},(_,i)=>Math.min(...d.slice(1265*i,1265*(i+1))));
if(minima.join()!=="-109,-149,-96,-111,-108,-98,-63,-95,-208")throw Error("minima");
for(const [i,j,n,g] of G.E)if(d[j]-d[i]>16*g+22*(n-g)-315)throw Error("cheap");
for(let i=0;i<G.N;i++)if(d[i]>0||-d[i]>args[Math.floor(i/1265)]-315||
   i<1265&&-d[i]>180)throw Error("fallback");
```

The graph permits extra edges, so the certificate does not infer the existence of a cycle from a permitted residue walk. Along any actual marked cycle the potential differences telescope. The numerical fraction follows from (16+22·6815479227973696/4300088629776831)/315 < .16149.
