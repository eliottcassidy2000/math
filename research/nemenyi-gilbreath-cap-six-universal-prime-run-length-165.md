# Cap-six runs have at most 165 consecutive odd primes

If every gap in a block of consecutive odd primes is at most 12, the block has **at most 165 primes**. This is a global statement about the length of capped runs, not a search through a bounded range of prime values. The bound is sharp in the prime-tuple admissibility relaxation: 32 retained 165-point patterns pass every prime. Dickson's conjecture would realize a guarded copy as actual consecutive primes. No actual 165-prime instance is claimed.

Combined with the [distance-64 parity veto](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md), this also rules out height 2 at depths 162 and 163 in any such run. The only possible windows at these depths would have 164 or 165 prime sites. Every candidate from the wheel fails a distance-64 half-gap parity comparison. Depths 64–161 are not excluded by this certificate.

## Whole-wheel states without multiplying the moduli

In the mod-30030 wheel, cut the cyclic sequence of units at every successive gap exceeding 12. An actual chain of primes larger than the tested primes must be contained in one component, since skipping units cannot cross a gap greater than 12. The cyclic component across zero contains only −1 and 1; it never meets our 160-site cutoff.

To add a new prime p, independently cover each possible missing residue among the current offsets, delete its sites, then split at the same gap threshold. This realizes each lift of a wheel component by CRT, up to translation. Keep complete offset lists, not just spans, and discard components shorter than 160. If a component already skips some residue mod p, retain its whole list and omit the other p−1 possibilities: its subsets are dominated even under every later residue deletion. Normalizing by translation preserves this dominance because every later residue is tested. This is a residue-placement version of the [marked prime-ending flow distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md): the wheel covers possibilities but does not locate actual primes.

```
last tested prime | retained normalized lists | largest size
13 | 6 | 253
17 | 20 | 235
19 | 22 | 214
23 | 22 | 182
29 | 14 | 178
31 | 16 | 171
37 | 6 | 168
41 | 16 | 167
43 | 26 | 167
47 | 94 | 166
53 | 94 | 166
59 | 94 | 166
61 | 664 | 165
```

For small starts at or below 61, the prime gap 113→127 already stops any such run, with far fewer than 165 sites before it. At length 165 none of the retained maximal lists can be a proper subset of another feasible list, so the 32 maximal lists are the exact wheel shapes. Recheck admissibility at all primes through 165; larger primes cannot be covered by 165 offsets. One admissible maximal list in half-gap encoding is
```
21234351231623313665121563642135631243654623421215612613534335343545315451632316512165154362361212432634321542135615342123343356312453124635135151515342334632361212
```
Its full span is 1066. For conditional consecutiveness, choose distinct guard primes larger than the span and the pattern size for each unmarked odd site. Choose a start progression making each unmarked odd site divisible by its guard, and preserve admissibility of the marked sites: differences have absolute value less than the guard prime, and at primes not dividing the progression its slopes are invertible. Dickson's conjecture then supplies simultaneous primes at the marked sites with no interlopers.

## Replay

```js
const sweep = (maxP,floor)=>{
const W=30030, C=new Uint8Array(W);for(const p of [3,5,7,11,13])for(let x=p;x<W;x+=p)C[x]=1;
function add(M,s){if(s.length>=floor){let v=s.map(x=>x-s[0]);M.set(v.join(","),v)}}
let B=new Map,s=[],last=-100;for(let x=1;x<W;x+=2)if(!C[x]){if(x-last>12){add(B,s);s=[]}s.push(x);last=x;}add(B,s);
let A=[...B.values()],out=[];
for(let p=13;p<=maxP;p++){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
if(p!==13){B=new Map;for(const a of A){const seen=new Set(a.map(x=>x%p));if(seen.size<p){add(B,a);continue;}for(let r=0;r<p;r++){let l=-100,v=[];for(const x of a)if(x%p!==r){if(x-l>12){add(B,v);v=[];}v.push(x);l=x;}add(B,v);}}A=[...B.values()];}
let max=A.reduce((t,a)=>Math.max(t,a.length),0);out.push([p,A.length,max]);if(A.length>40000||!A.length)break;}
return {out,A}}
const {out,A}=sweep(61,160)
if(out.at(-1).join()!=="61,664,165")throw Error("wheel")
let pass=[0,0,0];
for(const a of A)if(a.length>=164){
 const deletions=a.length===164?[-1]:Array.from({length:166},(_,i)=>i-1);
 for(const j of deletions){
  let b=a.filter((_,i)=>i!==j)
  if(b.some((x,i)=>i&&x-b[i-1]>12))continue
  let parity=b.slice(1).map((x,i)=>((x-b[i])/2)&1)
  pass[b.length-164]++
  if(parity.every((x,i)=>i<64||x===parity[i-64]))pass[2]++
 }
}
if(pass.join()!=="2774,32,0")throw Error("parity")
```

The final loop covers both full lists and one-site omissions. Some shorter lists can have multiple retained representatives, so the replay count 2774 is a count with multiplicity. No prime parameter range or probability model is used. This leaves the leading wall and unrestricted Gilbreath conjecture open.
