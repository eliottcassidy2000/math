# Mixed width-eight Pascal trains: exact costs through fourteen blocks

**FINITE-EXACT.** Start with letter 1 on an even alternating mask followed by letter 5 on a full mask. Use one positive integer C,K for the entire train, with 3 not dividing C; each later positive integer letter may choose its nonwrapping Pascal mask. Require a depth-eight first strict exceedance over the corresponding starting gap at **every** seam and all joined positions to be admissible. Extend the [three-block result](https://github.com/eliottcassidy2000/math/blob/df96cd36aec1be779a7acb937f48a93755b7e438/research/gilbreath-three-mixed-pascal-blocks-sharp-770.md). This is admissibility, not a claim of a consecutive-prime realization.

| Blocks | Minimum largest gap | Fifth letter when present | Last letter |
|---:|---:|---:|---:|
| 3 | 770 | | 19 |
| 4 | 2,090 | | 52 |
| 5 | 5,450 | 136 | 136 |
| 6 | 12,650 | 136 | 316 |
| 7 | 30,650 | 148 | 766 |
| 8 | 61,530 | 148 | 1538 |
| 9 | 125,570 | 148 | 3139 |
| 10 | 251,930 | 148 | 6298 |
| 11 | 538,010 | 148 | 13450 |
| 12 | 1,078,130 | 148 | 26953 |
| 13 | 2,185,610 | 148 | 54640 |
| 14 | 4,375,130 | 148 | 109378 |

All optima use (C,K)=(10,40). The optimum is unique through thirteen blocks; fourteen has two. The important break is at seven: **the cheapest five-block prefix cannot occur in the cheapest seven-block train.** The six-block optimum ends in (136,316), while the seven-block optimum ends in (148,367,766), paying a higher intermediate cost. A second such break is at thirteen: the optimum twelve-block prefix (ending in 26953) must instead end in 27175. At fourteen both branches return, with two terminal triples (26953,54668,109378) and (27175,54661,109378).

## Exhaustion boundary

Modulo 3 the previous seam lemma forces letter c=1 mod 3 to be even alternating and c=2 to be full, while c=0 is forbidden. Mod 2 and 5 force 10 dividing C,K; modulo 7 forces u=2v where u=C/10, v=K/10 are read modulo 7. In this normalization u=v mod 3 is nonzero, and u<3v. The first hit at a seam out of letter c into a positive letter d requires |d-c|v>u+cv, i.e. d>=2c+floor(u/v)+1. In particular d>=2c+1, giving the unconditional growth floor used both before and inside the search. Admissibility of a prefix is necessary for any extension of it. Each join extends the same partial tape, with one shared vertex; no prime wheel is restarted.

The replay enumerates all integer ratios and letters under a certified finite cap at each length. It checks wheel coverage over primes through the number of currently joined positions, ignoring 2 and 5 after dividing out the guaranteed factor 10; at those primes all physical offsets have residue zero. It then checks every winning witness again on **undivided** gaps and evaluates the depth-eight cones without using the seam formula. Larger prime wheels cannot be filled by cardinality. Run as Node.js.

```js
function front(n,cap){
 const P=Array.from({length:8*n},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
 let out=[],checks=0, visits=Array(n+1).fill(0);
 function safe(g){checks++;const L=g.length;for(const p of P){if(p>L+1)break;if(p===2||p===5)continue;let x=0;const R=new Set([0]);for(const h of g){x=(x+h)%p;R.add(x);}if(R.size===p)return false;}return true;}
 function add(g,u,v,c){for(let i=0;i<8;i++)g.push(c%3===1&&i%2?u:u+v*c);}
 const minc=5*2**(n-2)+(2**(n-2)-1);
 for(let v=1;1+minc*v<=cap;v++)for(let u=1;u<3*v&&u+minc*v<=cap;u++){
  if((u-2*v)%7||u%3===0||u%3!==v%3)continue;
  const g=[];add(g,u,v,1);add(g,u,v,5);
  if(!safe(g))continue;
  function rec(L){
   visits[L.length]++;
   const prev=L.at(-1);
   if(L.length===n){
    const newcap=u+prev*v;if(newcap<cap){cap=newcap;out=[];}out.push([u,v,...L]);return;
   }
   const factor=2**(n-L.length-1);
   for(let c=2*prev+Math.floor(u/v)+1;u+(factor*c+factor-1)*v<=cap;c++){
    if(c%3===0)continue;
    add(g,u,v,c);
    if(safe(g))rec([...L,c]);
    g.length-=8;
   }
  }
  rec([1,5]);
 }
 return {n,cap,out,checks,visits};
}

const budgets=[[3,77],[4,209],[5,545],[6,1265],[7,3149],[8,6797],[9,13797],[10,25193],[11,53801],[12,107813],[13,218673],[14,438821]];
const expected=[77,209,545,1265,3065,6153,12557,25193,53801,107813,218561,437513];
for(const [n,cap] of budgets) {
 const a=front(n,cap);
 if(a.cap!==expected[n-3]||a.out.length!==(n===14?2:1))throw Error(JSON.stringify(a));
 for(const [u,v,...letters] of a.out) {
  if(u!==1||v!==4)throw Error("ratio");
  const g=letters.flatMap(c=>Array.from({length:8},(_,i)=>10*(c%3===1&&i%2?u:u+c*v)));
  for(let p=2;p<=g.length+1;p++){
   let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
   if(!prime)continue;
   const R=new Set([0]);let x=0;for(const h of g){x=(x+h)%p;R.add(x);}
   if(R.size===p)throw Error("wheel failure");
  }
  for(let j=0;j<n-1;j++){
   let a=g.slice(8*j,8*j+9),T=a[0];
   for(let i=0;i<8;i++){
    if(a[0]>T)throw Error("early");
    a=a.slice(1).map((x,k)=>Math.abs(x-a[k]));
   }
   if(a[0]<=T)throw Error("no seam hit");
  }
 }
}

```
