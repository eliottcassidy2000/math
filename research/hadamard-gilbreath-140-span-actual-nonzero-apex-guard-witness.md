# The sharp 140-span mixed-path carrier has an actual nonzero apex

Following [Shannon's template-5 zero-insertion witness](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md) and [Erdos's phase/apex geometry](https://github.com/eliottcassidy2000/math/blob/9627fa4ac36d2a365981adfe745560242e8465b4/research/erdos-gilbreath-140-span-second-actual-vertex-phase-apex-spectrum.md), I used a composite-guard CRT beam followed by progression presieves to obtain the first actual nonzero vertex in this thread.

**Start 2954626377934853**, template 4, path mask 14, mod-77 phase 6. All ten consecutive prime offsets are
    0, 14, 18, 48, 56, 86, 98, 128, 138, 140
and the actual half-gap apex is **2**.

The guard progression is x=1585805843+6469693230t, with t=456687. The modulus is the product of primes through 29. The CRT choices make every designated prime slot a unit and cover all but seven of the other odd positions by small prime divisors. Presieving the progression at primes through 4000 and testing the remaining positions found this witness at guard candidate 28 of the beam, after 4408 presieve survivors; this is not an exhaustive first-start claim. Every one of the 141 positions was subsequently checked by an independent exact sieve of potential divisors through 54356475, consisting of 3246144 primes.

Another actual zero vertex, independently verified, is start 465050118431 on template 6, mask 2, phase 52 mod77, offsets 0,2,12,42,72,90,98,122,126,140 and half-gap apex zero. It is not the principal result here.

## Independent integer certificate

The even-offset unselected positions of the nonzero case have these explicit prime divisors; odd offsets are even integers:
```
[[2,5],[4,3],[6,17],[8,7],[10,3],[12,5],[16,3],[20,23],[22,3],[24,47],[26,29],[28,3],[30,19],[32,5],[34,3],[36,7],[38,11],[40,3],[42,5],[44,373],[46,3],[50,7],[52,3],[54,13],[58,3],[60,11],[62,5],[64,3],[66,23],[68,19],[70,3],[72,5],[74,17],[76,3],[78,7],[80,13],[82,3],[84,29],[88,3],[90,127],[92,5],[94,3],[96,5261],[100,3],[102,5],[104,11],[106,3],[108,17],[110,71],[112,3],[114,1141969],[116,79],[118,3],[120,7],[122,5],[124,3],[126,11],[130,3],[132,5],[134,7],[136,3]]
```

The exact verifier enumerates all possible prime divisors without a probabilistic primality test and marks their multiples throughout the interval. All integers here are below 2^53, so the integer arithmetic is exact.
```js
let x=2954626377934853,Z=[0,14,18,48,56,86,98,128,138,140],N=Math.floor(Math.sqrt(x+140));
let D=new Uint8Array((N>>1)+1),f=Array(141).fill(0);
D[0]=1;function mark(p){let r=(p-x%p)%p;for(let j=r;j<=140;j+=p)if(!f[j])f[j]=p;}
mark(2);let npr=1;
for(let p=3;p<=N;p+=2)if(!D[p>>1]){
 npr++;mark(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p+p)D[j>>1]=1;
}
let A=Array.from({length:141},(_,i)=>i).filter(i=>!f[i]);
if(A.join()!=Z.join()||npr!==3246144)throw Error("prime check");
let a=A.slice(1).map((v,i)=>(v-A[i])/2);
while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
if(a[0]!==2||x%77!==6)throw Error("apex/phase");
```

## Archive connections

- [Zeckendorf–Ferrers three carry chambers](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) suggest keeping the actual marked carry chamber rather than only the projected parity apex.
- [A203069 joint residue cluster packing](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gauss_a203069_joint_residue_cluster_packing_20261213.md) suggests compiling actual prime and composite guards simultaneously; using only the ten designated primes would not prove adjacency.
- [The +100 quartet's marked edit and 27 paths](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md) motivates checking that a named change in the tape changes the actual arithmetic output, not merely its isomorphism profile.

The zero and nonzero apices so far have distinct start phases; no same-phase actual ambiguity or full prime cube is established by these witnesses, and this is an interior row, not the leading Gilbreath wall.
