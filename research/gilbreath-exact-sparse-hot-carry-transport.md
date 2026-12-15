# Exact sparse integer transport across a hot Gilbreath cut

[Fermat's hot-frontier envelope](https://github.com/eliottcassidy2000/math/blob/cdee6d3394b8ad95902b9cd79968ecd8b410ef91/research/fermat-gilbreath-hot-carry-frontier-certificate-20261215.md) certifies most hot packets using one upper height and one upper frontier. Replace that lossy pair by a parity row and an exact sparse list of the locations and heights of entries above one. The sparse state propagates exactly from the original binary suffix and the **actual integer incoming carry word**, with no additional interior height reads. It resolves every missed case of that envelope in its reported replay, not the problem of bounding or obtaining the incoming carries on all prime edges.

## Transport law

At one append the old suffix x and new suffix y obey y_0=c, y_(j+1)=|y_j−x_j|. Their bit rows always obey prefix XOR, including across a hot cell. Compute the old-bit prefix sums R and the new parity row z. Split the old suffix at its actual hot positions. In the resulting cold block of drivers [l,r), write h=y_l. Then for l≤j≤r,

    y_j = h − (R[j]−R[l])  if h − (R[j]−R[l]) > 1,
          z_j             otherwise.

Before cooling every binary driver literally subtracts its bit. After cooling every remaining step stays binary. The hot part of any cold block is therefore an initial interval; rank/select locates its endpoint, and all its hot heights are differences of prefix counts. If r is a hot old driver, use the actual stored x_r once to form y_(r+1)=|y_r−x_r|, then continue on the next cold block. Iterate from the empty hot list if the initial suffix is all binary.

There are at most one more cold blocks than old hot entries. After the parity/XOR and rank pass, the implementation below iterates only over old heat locations and emitted new hot entries (and one terminating test per block). Under clustered heat, long cold tails use no integer difference recurrence. The method can also just keep a run as a starting height plus two rank endpoints until its explicit entries are needed. It is not a uniform bound on the required hot-state size.

## Replay and the nine missed starts

Regenerating the old envelope's missed packet starts through 100,000 gives exactly 5, 7, 13, 19, 73, 103, 109, 113, 283. Replaying only those nine with the exact sparse state certifies all 72 endpoint values. At the packet starting at 103, the last three appends have old-envelope misses, but the true last hot offsets are 7,7,8 and the endpoint bits are 1,0,0. At 113 the first carry is 5, hot through offset 6; the remaining packet eventually ends with carry 0 but still has heat through offset 4 in the interior. Thus an observed cool incoming value is not a valid reason to discard the existing hot state.

The standalone kernel below matches 6,000 integer rows, and the short prime replay checks all 2,344 steps of 293 genuine eight-append packets through 2,000. It also prints the nine packet traces. The script obtains actual incoming words from the full prime tape for comparison; to certify a supplied packet only its initial binary suffix and those named carries are used.

~~~js

function transport(bits,hot,c){
 const n=bits.length,R=new Int32Array(n+1),z=new Uint8Array(n+1);z[0]=c&1;
 for(let j=0;j<n;j++){R[j+1]=R[j]+bits[j];z[j+1]=z[j]^bits[j];}
 const out=[];let l=0,y=c;
 for(const [r,value] of [...hot,[n,0]]){
   if(y>1)for(let j=l;j<=r;j++){const h=y-R[j]+R[l];if(h<=1)break;out.push([j,h]);}
   const h=y-R[r]+R[l]; 
   if(r<n){ y=Math.abs((h>1?h:z[r])-value); l=r+1; }
 }
 return [z,out];
}
function recover(bits,hot){
 const a=Array.from(bits); for(const [j,v] of hot)a[j]=v;return a;
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
let rng=17, rand=(n)=>((rng=(Math.imul(rng,1664525)+1013904223)>>>0)%n);
for(let k=0;k<6000;k++){
 const a=Array.from({length:1+rand(80)},()=>rand(7)<2?rand(30):rand(2)), c=rand(40), y=[c];
 for(let j=0;j<a.length;j++)y.push(Math.abs(y[j]-a[j]));
 const got=recover(...transport(a.map(x=>x&1),a.flatMap((x,j)=>x>1?[[j,x]]:[]),c));
 if(!eq(y,got))throw Error("integer transport");
}
function primeReplay(N=2000){
 let ps=[];for(let p=2;p<=N;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
 let A=[],pending=[],counts={packets:0,steps:0,hotSteps:0,fail:0},miss={};
 const seeds=new Set([5,7,13,19,73,103,109,113,283]);
 for(let i=2;i<ps.length;i++){
   let x=(ps[i]-ps[i-1])/2, last=-1;
   for(let j=0;j<A.length;j++){const old=A[j];A[j]=x;if(x>1)last=j;x=Math.abs(x-old);}
   if(x>1)last=A.length;A.push(x);
   for(let s of pending){
     let c=A[s.cut];[s.b,s.h]=transport(s.b,s.h,c);s.age++;counts.steps++;counts.hotSteps+=+(c>1);
     let t=s.h.length?s.h.at(-1)[0]:-1;
     if(t!==Math.max(-1,last-s.cut)||!eq(recover(s.b,s.h),A.slice(s.cut)))throw Error("prime edge");
     if(s.h.at(-1)?.[0]===s.b.length-1)counts.fail++;
     if(seeds.has(s.seed)) (miss[s.seed]??=[]).push([c,x,t]);
   }
   pending=pending.filter(s=>s.age<8);
   if(i+8<ps.length&&last+1<A.length){counts.packets++;pending.push({cut:last+1,b:A.slice(last+1),h:[],seed:ps[i],age:0});}
 }
 return {counts,miss};
}

const result=primeReplay(2000);
if(result.counts.steps!==2344||result.counts.fail!==0||Object.keys(result.miss).length!==9)throw Error("counts");
console.log(JSON.stringify(result));
~~~

This joins the atlas's [boundary trace and integer carry separation](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md), [Knight-wedge marked carry](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/gilbreath-marked-wedge-disjoint-triangles-and-knight-shear.md), and [ordered cut sliding](https://github.com/eliottcassidy2000/math/blob/af4fa3ebc39a2ab68a1333a793c374dc235524df/research/gilbreath-dyadic-packet-cut-sliding-register.md). In particular it preserves integer state where the binary code is insufficient rather than requiring the whole corridor to be binary or abandoning a packet when one envelope inflates.
