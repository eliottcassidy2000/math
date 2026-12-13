# First prime septuple admitting two simultaneous seven-cycles

[The mixed-seam gap replay](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524) rules out two moved orbits through p=765,625. The exact global first hit is **p=2,158,693**, with H=15,110,851. More generally for prime p≤2,916,836 there is a witness at H=7p whose order-seven automorphism moves at least two seven-orbits **if and only if p=2,158,693 or 2,163,467**. Either upper witness has 14 vertices. Both ordinary p endpoints are already realized on 13 vertices by [the paired archive witnesses](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de). We do not claim that a count on this list has no alternative one-orbit realization.

## Why arbitrary extra vertices cannot beat the two-block census

At least one seam between moved seven-orbits must be nonuniform. Otherwise each of the rotations on two separate orbits acts independently (fixed vertices are uniform to each orbit), forcing 49 to divide H by the free automorphism action on ordered Hamiltonian paths. Put U equal to the union of a nonuniform pair. The [induced two-block floor and one-distinguishing-vertex floor](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524) are respectively 4,698,337 and 20,417,859.

* A third moved orbit gives at least 4,698,337·175=822,208,975 paths, by retaining in the [positive odd-cycle expansion](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/chanpak_63_group_actions_20261129/GROUPS.md) only the disjoint packings internal to U and the third orbit. This product bound works for those two induced sets even though U is not a single permutation orbit.
* With just two moved orbits and H<20,417,859, no fixed vertex can distinguish the blocks. Thus U is a module. It is strongly connected because both blocks are strong and the seam runs both ways. Its containing strong component has height divisible by 7 and at least 4,698,337; because H=7p, all other strong components are singleton and can be discarded.
* If the quotient of that strong component by U has more than one vertex, it is strong and has at least three Hamiltonian paths; each is an uninterrupted visit to U and contributes H(U) paths. In addition, a Hamiltonian **cycle** of the quotient, started and ended at the contracted vertex, gives a separate host word with two visits to U. Any ordered partition of U into two nonempty directed paths lifts that word, and cutting each Hamilton path of U at each of its 13 gaps gives 13H(U) different such ordered partitions. Thus this case forces H≥16H(U)≥75,173,392. This repeated-root term is what sharpens the earlier bound of 3H(U), which alone does not exclude additional host boards near the first prime hit.

Consequently throughout the stated window any two-orbit witness reduces to the bare pair plus singleton padding. This is a finite-witness reduction valid at arbitrary order in that window, not just an exhaustive enumeration through a fixed number of vertices.

## Bare-pair audit

Reduce the first circulant half-set to the carousel or Paley by common cyclic scaling; retain all eight half-sets on the second orbit; rotate the cross contact mask to its least cyclic representative. The resulting 288 tables (not necessarily pairwise nonisomorphic) include all nonuniform oriented seams. They give five prime cofactors in total: 2,158,693; 2,163,467; 3,513,421; 3,520,009; 3,550,843. Only the first two are below the distinguishing-vertex threshold. The minimum pair can also be specified by internal difference masks 14,42 and cross mask 3, as in the paired-witness archive. The independent forward subset-path replay below checks the exhaustive list and primality by trial division.

```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Int32Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const isP=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(d=>n%d);
let min=Infinity,hit=[],ps=new Map(),np=0;
for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s)){
 const h=H(A[a],A[b],s,0),p=h/7;
 if(h%7)throw Error([a,b,s,h]);if(!isP(p))continue;
 np++;ps.set(p,1+(ps.get(p)||0));
 if(p<min){min=p;hit=[]}if(p===min)hit.push({a,b,s,h});
}
if(min!==2158693||[...ps].sort((a,b)=>a[0]-b[0]).map(x=>x[0]).join()!=="2158693,2163467,3513421,3520009,3550843")throw Error("audit");
console.log({min,hit,np,ps:[...ps].sort((a,b)=>a[0]-b[0])});
```
