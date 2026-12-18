# The complete small-prime exception for the width-six hard pair

[Euler pinned the separation 44,246](https://github.com/eliottcassidy2000/math/blob/fa2b067c157442bc1b60fd24fbf585bd5b90102f/research/gilbreath-hard-pair-original-spacing-pinned-by-eleven.md). We can classify *every* actual occurrence pair whose old union fails a prime wheel, regardless of which start comes earlier. There is also an independent sieve check across all old occurrences through 10^8, not just at the pinned spacing.

Let A=(1,2,1,2,3,1), B=(3,2,1,2,3,1) be the old width-six words of half-gaps. Their actual relative sites are a=(0,2,6,8,12,18,20) and b=(0,6,10,12,16,22,24). Denote the actual starting primes by s,t respectively.

## All exceptional old unions

For any two actual consecutive-prime occurrences, the old translated union fails admissibility **iff s=11 and t≡4 mod 11**. In particular every bad spacing is pinned to the *same* beginning of the A pattern; the obstruction is not a movable pair.

There are at most 14 prime sites, so an obstructing wheel is one of 3,5,7,11,13 (2 is automatic); one selected prime must actually equal that wheel prime. Checking the starts at most 13 leaves only A starting at 11 and no B word. With A fixed at 11, test the five residue wheels on the B start. Since all B sites exceed the wheel prime, their residues must all be nonzero at this actual start. Among those permitted starts the only pair (wheel, B residue) for which the union fills the wheel is (11,4). The replay checks both implications.

At any such nonmovable spacing the shared literal continuation has length at most **three**, independently of cap and parity. Starting from the A end 31, its first four actual next half-gaps are (3,2,1,2); those would put the fourth new B prime at t+40, divisible by 11 because t≡4 mod 11, and larger than 11. This removes the need to check a first half-gap separately at each exception. The bound three is sharp conditional on Dickson: append (3,2,1) to B. The resulting ten-site tape misses residues modulo 3,5,7, and none of its offsets is 7 modulo 11. Thus t≡4 modulo 11 is allowed, and distinct auxiliary primes assigned to skipped sites force them composite without hitting any marked prime form. This does not give an unconditional occurrence of the length-three exception.

## Excluding all small-prime escapes at the first separator

If a pair shares five literal half-gaps, then its A occurrence **cannot** start at 11, even at an admissible old spacing. The forced first five at 11 are (3,2,1,2,3). Appending them to B saturates mod 7; the only possible small prime start for such a B tape is 7, which does not have the required B word. Therefore both starts exceed 31 (the replay checks all small old starts). In particular any *actual* paired length-nine probe must have an admissible 32-site union: its covering prime could be at most 31, and no selected prime is that small. So the [28 relative classes for the cap-six separator](https://github.com/eliottcassidy2000/math/blob/387a37f9bb93c6764b15b6e17c08c410c1814349/research/gilbreath-hard-pair-probe-lifetime-and-relative-shift.md) are an unconditional necessary condition for its literal realization at **any** spacing. There is no remaining exceptional small-prime bypass at that deadline.

## Finite census of literal continuations

A sieve through 100,000,000 gives **13** occurrences of A and **19** of B, with both next gaps present in range for every occurrence. Among the 247 pairs, **33** have the same first actual next half-gap and **none** the same second. For example A at 11 and B at 10,873,117 agree on the first half-gap 3 and then take 2 and 12. So the observed equality of old right records does not lead to a realized separator in this range. This census does not bound movable pairs beyond the sieve.

Archive lenses: [positive signed differences and actual prime obstructions](https://github.com/eliottcassidy2000/math/blob/60fe42bf89d9fddbd181ff8effa60470f79cd2e7/research/gilbreath-three-decreases.md) distinguish geometry from prime realization; [the affine Collatz blueprint](https://github.com/eliottcassidy2000/math/blob/60fe42bf89d9fddbd181ff8effa60470f79cd2e7/05-knowledge/results/collatz_blueprint_20260921_affine.md) keeps finite exceptional offsets separate from stable residue families; [first-visible source Witt coefficients](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02a2b79880a6803d492cd1664d2cd7525bc87d86/sources/witt-strict-window-exact-annihilator-and-joint-kernels.md) likewise separate where a read must happen from whether its chosen witness actually exists.

## Replay

```js
const A=[1,2,1,2,3,1], B=[3,2,1,2,3,1], a=[0,2,6,8,12,18,20], b=[0,6,10,12,16,22,24];
function pr(t){if(t<2)return false;for(let d=2;d*d<=t;d++)if(t%d===0)return false;return true;}
function tape(t,k){const w=[];for(let j=0;j<k;j++){let u=t;while(!pr(++t));w.push((t-u)/2);}return w;}
const oldA=[],oldB=[];
for(let p=2;p<=31;p++)if(pr(p)){
 const w=tape(p,6).join();if(w===A.join())oldA.push(p);if(w===B.join())oldB.push(p);
}
if(oldA.join()!=="11"||oldB.length)throw Error("small anchors");
const first=tape(11,11).slice(6);
if(first.join()!=="3,2,1,2,3")throw Error("first prefix");
let bad=[];
for(const p of [3,5,7,11,13])for(let v=0;v<p;v++){
 if(b.some(x=>(v+x)%p===0))continue;
 let m=new Set([...a.map(x=>x%p),...b.map(x=>((x+v-11)%p+p)%p)]);
 if(m.size===p)bad.push([p,v]);
}
if(JSON.stringify(bad)!=="[[11,4]]"||(4+40)%11)throw Error("old shift");
const t=[...B,...first], S=t.reduce((z,x)=>(z.push(z.at(-1)+2*x),z),[0]);
if(new Set(S.map(x=>x%7)).size!==7||
 S.map(x=>7-x).filter(x=>x>=2).some(x=>tape(x,t.length).join()===t.join()))throw Error("five-step obstruction");
const N=100000000,mark=new Uint8Array((N>>1)+1),counts=[[],[]],recent=[],starts=[],pending=[];
for(let p=3;p*p<=N;p+=2)if(!mark[p>>1])for(let j=p*p;j<=N;j+=2*p)mark[j>>1]=1;
let old=0;
for(let p=3;p<=N;p+=2)if(!mark[p>>1]){
 const q=old;old=p;if(!q)continue;const x=(p-q)/2;
 for(let i=pending.length-1;i>=0;i--){pending[i].w.push(x);if(pending[i].w.length===2)pending.splice(i,1);}
 recent.push(x);starts.push(q);if(recent.length>6){recent.shift();starts.shift();}
 if(recent.length!==6)continue;
 const s=recent.join(),i=s===A.join()?0:s===B.join()?1:-1;
 if(i>=0){const v={start:starts[0],w:[]};counts[i].push(v);pending.push(v);}
}
if(counts.map(x=>x.length).join()!=="13,19"||pending.length)throw Error("census");
let firsts=0,seconds=0;
for(const u of counts[0])for(const v of counts[1])if(u.w[0]===v.w[0]){firsts++;if(u.w[1]===v.w[1])seconds++;}
if(firsts!==33||seconds!==0)throw Error("length cap in range");
console.log({oldAPrime:11, oldUnionsBadOnlyAt:[11,4], firsts, seconds});

```
