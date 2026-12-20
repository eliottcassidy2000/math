# Sign-lock and four-mask readout after the one-phase Brier repair

Start from the four minimum 18-guard templates of the [one-mobile-old-guard model](https://github.com/eliottcassidy2000/math/blob/12b88b5cb4d0e346ff2513354888aa71ec283425/research/gauss-brier240-one-rephase-eighteen.md). Holding the **unordered** pair of sign phases at each prime fixed, allow arbitrary swapping of those signs. Exactly eight of the potential sign assignments preserve cover, independently for each template. They are flips of these three blocks:
- the 13 old labels other than 61681 and 4562284561;
- the short new trio 257, 97, 673;
- the pair 61681 and 4562284561.

This refines the 19-guard sign lock calculated by [Weil](https://github.com/eliottcassidy2000/math/blob/a8c74bd5332b27e514cc323891eba5d7d6533987/research/weil-brier240-sign-lock-and-sharp-noisy-parity-reads.md). The two remaining old guards become a separate switch; clean pairwise XOR testing of the sign assignment requires exactly 15 tests. Within-block trees attain 15, and on a valid assignment any fewer binary linear tests leave an ambiguity in a coset of dimension greater than three. This lower bound holds adaptively on any valid transcript as well.

The four resulting joint-erasure masks all have 28 protected phases and worst signed loss 108. They have a common 20-phase core plus one choice from each of two pairs of four-element sets:
- {7,103,151,199} vs {31,79,127,223};
- {38,118,158,238} vs {58,98,178,218}.

Both choices are independent. Thus a physical membership query reads at most one of two hidden bits, up to complement. The exact budgets with distinct physical sites are 2 with no lie, 6 fixed with one lie, and 5 adaptive with one lie. Fixed one-lie readout needs distance three for each bit separately. Adaptive: query one bit twice; disagreement spends the error, and one more read of each bit finishes. If those two readings agree, use two, or on disagreement three, of the other bit. On a putative four-read adaptive protocol, every clean transcript must read each bit twice (otherwise flipping the under-read bit plus one lie mimics it). Follow a clean transcript until its last read, then flip that last answer. The two underlying values of the last queried bit now each fit one lie, since it was read just twice. This proves 5 even allowing adaptive polarity changes.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]], ds=[16,48,48,40],ps=[257,97,673,61681];
const combos=[[7,15,47,18],[7,47,15,18],[15,23,39,18],[15,39,23,18]], masksExpected=["15,25,31,35,38,51,55,75,79,85,95,111,115,118,127,135,145,155,158,171,175,195,205,215,223,231,235,238","15,25,31,35,51,55,58,75,79,85,95,98,111,115,127,135,145,155,171,175,178,195,205,215,218,223,231,235","7,15,25,35,38,51,55,75,85,95,103,111,115,118,135,145,151,155,158,171,175,195,199,205,215,231,235,238","7,15,25,35,51,55,58,75,85,95,98,103,111,115,135,145,151,155,171,175,178,195,199,205,215,218,231,235"];
const full=(1n<<480n)-1n,masks=new Set();
function pack(d,r,s){let m=0n;for(let i=0;i<240;i++){if(i%d===r)m|=1n<<BigInt(i);if(i%d===s)m|=1n<<BigInt(i+240);}return m;}
for(const v of combos){
 const R=A.concat(ds.map((d,j)=>[ps[j],d,v[j],(v[j]+d/2)%d]));
 const bank=R.map(([p,d,r,s])=>[pack(d,r,s),pack(d,s,r)]),tail=Array(19).fill(0n), found=[];
 for(let j=17;j>=0;j--)tail[j]=tail[j+1]|bank[j][0]|bank[j][1];
 function go(i,m,c){
  if((m|tail[i])!==full)return;
  if(i<18){go(i+1,m|bank[i][0],c);go(i+1,m|bank[i][1],c|(1<<i));return;}
  found.push(c);
  const C=Array.from({length:480},(_,e)=>bank.flatMap((p,j)=>(p[c>>j&1]>>BigInt(e)&1n)?[j]:[]));
  const H=Array.from({length:240},(_,e)=>e).filter(e=>C[e].length>=2&&C[240+e].length>=2);
  let worst=Math.max(...bank.map((_,j)=>C.filter(t=>t.length===1&&t[0]===j).length));
  if(H.length!==28||worst!==108)throw Error("erasure");masks.add(H.join(","));
 }
 go(0,0n,0);
 if(found.sort((a,b)=>a-b).join()!=="0,8191,114688,122879,139264,147455,253952,262143")throw Error("sign lock");
}
if(JSON.stringify([...masks].sort())!==JSON.stringify(masksExpected))throw Error("masks");
```
