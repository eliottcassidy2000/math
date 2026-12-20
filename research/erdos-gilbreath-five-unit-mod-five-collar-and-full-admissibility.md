# The compulsory mod-5 wheel clips the five-unit Gilbreath collar

Same setting as [Shannon's marked collar](https://github.com/eliottcassidy2000/math/blob/08216dbabab5b93a761f47f9821209ad9bc5221d/research/shannon-gilbreath-five-unit-exact-marked-collar-two-wheel-bound.md): q≥11 prime, q≡1 mod 3, half-gaps capped at q+5, p the first odd prime not dividing q+8. Let M(p) be [Neményi's optimal pure-cycle spacing](https://github.com/eliottcassidy2000/math/blob/3e02b9d37a16f5a730542013c2e707a9c7c22962/research/nemenyi-gilbreath-five-unit-exact-blocker-rounding.md). Here p≥7, so q≡−8 mod 5 automatically.

The exact maximum raw half-gap length in the joint mod-3, mod-5 and mod-p model is

    C(p) = M(p)        for p≡1,3,5 mod 7,
         = M(p)−1      for p≡2,4,6 mod 7,

except C(7)=18 and C(41)=111. Moreover this is the **full admissibility** maximum when maximizing over legal prime q for a fixed p≥7, not merely a three-wheel maximum. This does not prove attainment by actual consecutive primes. In the earlier actual-prime argument one can replace B(p) by C(p): at most C(p)−2 positive second-row outputs with all marked primes above p, or C(p)+1 including the early-start allowance.

## A named branch survives when the longest collar fails

Use the orientation (3,4,q+5,q+4) from Shannon. In half-gap coordinates its full pure cycle covers offsets 0,3,7,q+12; at q≡−8 mod 5 this gives {0,2,3,4}. All longer words of interest traverse the cycle completely: collars have length at most five and noncycling words have length at most six. Reversal preserves local admissibility.

Before gap q+4, the longest possible incoming collar is (q+1,q+2,1,2,q+3). Reading back from offset q+12, the last three steps introduce 9,7,6 when q is replaced by −8. The 6 fills the sole missing class modulo 5. Thus neither length four nor length five, nor even the length-three suffix of that collar, can survive once a full cycle occurs. But the *other* length-three branch (3,2,q+3) introduces 9,7,4 instead. All are already present modulo 5. The only other nonempty collar is gap 5 before gap 4 and contributes offset −2, also already present. Exhausting incoming paths in Shannon's finite graph gives exactly these options: at q+4 the nonempty paths are (q+3), (2,q+3), (1,2,q+3), (q+2,1,2,q+3), (q+1,q+2,1,2,q+3), and (3,2,q+3).

This is the same distinction as the [marked square-sum zigzag](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) and the [BSD named endpoint audit](https://github.com/eliottcassidy2000/math/blob/93c046bcf7001494631446ff80139b69e2581920/research/cauchy-bsd-weighted-ordinary-last-block-named-endpoint.md): length alone does not identify which named branch is admissible.

## Sharp maximum and all-wheel construction

The surviving collar lengths in cycle order are (0,1,0,3). For a pure hit spacing G starting at label i, maximize G−2−d+c_(i+1+d mod 4) over d=0,1,2,3. The bonuses are (−1,0,1,−2). For p≥127 Shannon's two tents still contain the maximum: gaps outside them are at most 13p/5+2 before at most one extra is added, and nonmaximal gaps inside them are <2p. The four branch labels are (2,0,1,1), so subtract (7,−7,0,0) from the four defects in each of Shannon's rows. This yields the stated minimum defects and hence C(p). For p mod 7 even the maximizing phase starts after hit 0 with trim zero and collar (5); its added endpoint relative to that hit is −2 and cannot equal zero mod p. For p mod 7 odd it starts after hit 1 with trim one and collar (3,2,q+3); its extra endpoints relative to that hit are 6,4,1 and cannot equal zero mod p. Both choices use the same legal p-phases as in Shannon. The smaller primes, including the exceptions, are checked by the finite product board below.

For a fixed p, retain an extremal word and its maximizing q residue mod p. Require q odd and q≡−8 mod every other odd prime r up to C(p)+1. These conditions are compatible by CRT, and all q residues are units, so Dirichlet gives arbitrarily large prime q in that class. At an additional wheel r≥7 where q≡−8, the offset set from the full cycle plus any allowed collar has at most five distinct integer values after substitution (the step around the cycle is zero). Thus it cannot fill r. Mod 3 and mod 5 already pass; the offsets in prime coordinates are twice the half-gap coordinates, so they also miss a class mod 2. Primes larger than C(p)+1 see fewer marked positions than their modulus. This proves full admissibility for the retained word. The small-prime maximizing words have at least 18 gaps, so also contain a full pure cycle and use only the listed surviving collars. The argument supplies templates, not consecutive primes.

## Replay

The finite product graph below follows Shannon's replay, replacing the p state by a shared residue mod 5p. It checks the exact maxima at every prime 7≤p≤151. The table labels 14 through 18 are q+1 through q+5, respectively.

```js
const mod=(x,n)=>(x%n+n)%n;
function board(r){const q=13,A=Array.from({length:10},(_,i)=>i<5?i+1:q+i-4);
 const V=A.flatMap(a=>[1,2].flatMap(z=>[0,1].filter(l=>mod(z-a,3)!==0).map(l=>[a,z,l])));
 const E=V.map(([a,z,l])=>V.flatMap(([b,y,h],i)=>(Math.abs(a-b)===r+q*l&&mod(z+b,3)===y&&h===1-l)?[i]:[]));return [V,E]}
const [V,E]=board(1);
const cycles=[];for(let u=0;u<V.length;u++){function g(W){for(let v of E[W.at(-1)])if(v===u)cycles.push(W);else if(v>u&&!W.includes(v))g([...W,v])}g([u]);}
if(cycles.length!==2)throw Error("cycles");
const cyc=new Set(cycles.flat()),first=cycles.find(c=>V[c[0]][0]===3&&V[c[1]][0]===4);
const inlens=[];for(const v of first){
 if(E[v].some(w=>!cyc.has(w)))throw Error("exit");
 let best=[];function back(W){if(W.length>best.length)best=W;for(let i=0;i<V.length;i++)if(E[i].includes(W.at(-1))&&!cyc.has(i)&&!W.includes(i))back([...W,i])}
 back([v]);inlens.push(best.length-1);
 if(V[v][0]===17&&best.slice(1).reverse().map(i=>V[i][0]).join()!=="14,15,1,2,16")throw Error("collar");
}
if(inlens.join()!=="0,1,0,5")throw Error("collar lengths");
function longest(p,q0){
 const m=5*p,a=V.map(([a])=>mod(a>5?a-13+q0:a,m)),memo=new Int32Array(V.length*m).fill(-1);
 const ok=z=>z%5!==0&&z%p!==0;
 function go(i,z){if(!ok(z)||!ok(mod(z-a[i],m)))return 0;let k=i*m+z;if(memo[k]===-2)throw Error("cycle");if(memo[k]>=0)return memo[k];memo[k]=-2;let mx=0;for(let j of E[i])mx=Math.max(mx,go(j,mod(z+a[j],m)));return memo[k]=mx+1}
 let best=0;for(let i=0;i<V.length;i++)for(let z=1;z<m;z++)best=Math.max(best,go(i,z));return best;
}
function M(p){return (20*p-[7,41,5,25,17,9,29][p%7])/7-(p===41?2:0)}
const B=p=>p===7?18:p===41?111:M(p)-(p%7%2===0?1:0);
for(let p=7;p<=151;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 let best=0;for(let q0=2;q0<5*p;q0+=5)if(q0%p!==0&&(q0+8)%p!==0)best=Math.max(best,longest(p,q0));
 if(best!==B(p))throw Error([p,best,B(p)]);
}

```

**Companion cases.** [Neményi handles the separate first blocker p=5](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md): the unique 15-gap word up to reversal survives exactly the stated joint congruences at 5, 7 and 11. Together these results give the sharp raw admissibility maximum for every fixed first blocker (3 cannot be the first because q≡1 mod 3). For particular q the maximum can be lower; see [Euler's eleven-collar classifier](https://github.com/eliottcassidy2000/math/blob/1f9bc3e39983cf85dc84a043410a274371cc0f71/research/euler-gilbreath-five-unit-all-wheel-eleven-collars.md) and [the fixed-q interval compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md).
