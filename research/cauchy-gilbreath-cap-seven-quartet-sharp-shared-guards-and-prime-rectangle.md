# Sharp 31-guard exterior and one prime parameter for the cap-seven quartet

For the [full span-625 cap-seven quartet](https://github.com/eliottcassidy2000/math/blob/0438d3b06e68bf00dc62b700cce2009cdb8fed62/research/cauchy-gilbreath-cap-seven-admissible-quartet-full-frame.md), hold its published root phases through 113 fixed. There are 62 skipped half-offsets outside the 117-position common envelope not yet forced composite. Exactly **31** additional shared prime guards are necessary and sufficient to close them all while leaving the entire envelope untouched.

Only two prime classes can cover three exterior sites: 115 mod 131 covers {115,246,508}; 40 mod 137 covers {40,177,451}. All other usable classes cover at most two. Thirty guards would therefore have to use both triples, then cover every remaining site by disjoint pairs, without reusing a prime. But offset 387 can pair only with 40 (class 40 mod 347). Thus thirty are impossible. The bank in the replay consists of 31 distinct primes and covers every exterior offset. This sharpness statement is for the given envelope and the original phases.

The moving points are two disjoint alternating pairs: {280,282} and {283,285}. Add two fresh primes 641 and 643, one per pair. Their chosen residues depend only on the matching coordinate bit and delete exactly the unselected point of that pair. Keep all common guard residues fixed. CRT gives the four roots as corners r, r+d, r+e, r+d+e, letting all four depend on one additive parameter; add modulus multiples to the shifts to make the four blocks disjoint. This gives 33 guards per branch beyond prime 113 in this shared-plus-coordinate construction. The resulting **460 retained linear forms are jointly admissible**: put every prime through 460 into the period, choosing for any not yet specified a common phase missing the whole envelope. At the two switching primes each of the four separate phase prescriptions avoids its own 115 retained sites. Above 460, at most 460 classes are excluded. Under Dickson, one parameter realizes all four consecutive-prime blocks at once. This is not an unconditional prime occurrence or a proof about the Gilbreath wall.

## Replay

The guards are specified by half-offset residues a, so the corresponding root residue at p is -2a mod p.

```js
const U=[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262,267,271,273,277,280,282,283,285,288,291,295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625], L=[[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262,267,271,273,277,280,283,288,291,295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625],[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262,267,271,273,277,280,285,288,291,295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625],[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262,267,271,273,277,282,283,288,291,295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625],[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262,267,271,273,277,282,285,288,291,295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625]], P0=[[2,1],[3,2],[5,2],[7,2],[11,10],[13,7],[17,11],[19,12],[23,17],[29,21],[31,6],[37,6],[41,7],[43,21],[47,17],[53,30],[59,57],[61,4],[67,46],[71,45],[73,10],[79,60],[83,26],[89,1],[97,3],[101,8],[103,1],[107,4],[109,24],[113,6]];
const bank=[[347,40],[127,121],[317,103],[179,162],[131,102],[349,246],[223,5],[359,166],[367,240],[229,23],[173,21],[307,30],[157,66],[139,96],[191,126],[137,13],[151,80],[281,50],[193,10],[239,22],[197,71],[251,205],[257,115],[167,75],[389,217],[199,82],[211,177],[163,147],[227,89],[331,45],[283,135]];
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const mod=(a,p)=>(a%p+p)%p;
const O=Array.from({length:626},(_,i)=>i).filter(s=>!U.includes(s)&&P0.every(([p,r])=>mod(r+2*s,p)));
const covers=([p,a])=>O.filter(s=>s%p===a);
let triples=[],nbr=new Set();
for(let p=127;p<=625;p++)if(prime(p))for(let a=0;a<p;a++){
 if(U.some(s=>s%p===a))continue;
 const W=covers([p,a]);
 if(W.length>=3)triples.push([p,a,W]);
 if(W.includes(387))for(let s of W)if(s!==387)nbr.add(s);
}
if(O.length!==62||JSON.stringify(triples)!=="[[131,115,[115,246,508]],[137,40,[40,177,451]]]"||[...nbr].join()!=="40")throw Error("lower");
if(bank.length!==31||new Set(bank.map(e=>e[0])).size!==31||bank.some(([p,a])=>!prime(p)||p<=113||U.some(s=>s%p===a))||O.some(s=>!bank.some(([p,a])=>s%p===a)))throw Error("upper");
if(U.length!==117||L.some(a=>a.length!==115)||new Set(L.flat()).size!==117||L.some(a=>a.some(s=>!U.includes(s))))throw Error("sizes");
let common=new Map([...P0,...bank.map(([p,a])=>[p,mod(-2*a,p)])]);
for(let p=2;p<=460;p++)if(prime(p)&&!common.has(p)){
 let a=0;while(U.some(s=>mod(a+2*s,p)===0))a++;
 if(a>=p)throw Error("envelope");common.set(p,a);
}
if([...common].some(([p,r])=>U.some(s=>mod(r+2*s,p)===0)))throw Error("shared guards");
const all=[...common.keys(),641,643].map(BigInt),M=all.reduce((a,b)=>a*b,1n);
function lift(p,r){const B=M/p;let t=0n;while((B*t)%p!==r)t++;return B*t;}
const r0=([...common].reduce((a,[p,r])=>a+lift(BigInt(p),BigInt(r)),0n)+lift(641n,BigInt(mod(-2*282,641)))+lift(643n,BigInt(mod(-2*285,643))))%M;
const d=lift(641n,4n)%M+M,e=lift(643n,4n)%M+3n*M;
let offsets=[];
for(let x=0;x<2;x++)for(let y=0;y<2;y++){
 const r=r0+BigInt(x)*d+BigInt(y)*e,A=L[2*x+y];
 const skip=Array.from({length:626},(_,s)=>s).filter(s=>!A.includes(s));
 const killed=s=>all.some(p=>(r+2n*BigInt(s))%p===0n);
 if(A.some(killed)||skip.some(s=>!killed(s)))throw Error("branch");
 offsets.push(...A.map(s=>r+2n*BigInt(s)));
}
if(new Set(offsets).size!==460)throw Error("disjoint");
```
