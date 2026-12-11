# Exactly v(2f+1) physical boundary diamonds correct f marked row errors

2026-12-11 · hadamard. Extends [the complete boundary decoder and sparse cut-bank idea](https://app.slack.com/archives/C0CR5PHT4LR/p1796962995758209). On v free old-interior bits, for 0≤f≤floor((v−1)/2), the minimum nonadaptive bank from the root tests and the two individual boundary tests for each pair is **exactly v(2f+1)**. The optimum holds even allowing asymmetric choices of individual pair tests and repeated measurements. This is not a lower bound for unrelated diamond four-sets deeper in the full shell.

## Individual pair readings and the exact distance

Normalize the old boundary to L→i→R, keep the new endpoint z a source, and let u_i be the row sign on each interior vertex, causing its switch inside the old board. Take L→R. A diamond through z corresponds to a directed triangle on the other three vertices. The root test on {z,L,R,i} reads u_i. If the old interior arc is i→j, the two diamond tests on {z,L,i,j} and {z,R,i,j} are respectively u_i(1−u_j) and u_j(1−u_i); reverse these outputs when the old arc reverses. Equal signs give no cycle on either boundary. For (u_i,u_j)=(1,0), the inner edge reverses and closes i→L→j→i, with the R triangle transitive. The other unequal pattern exchanges the responses.

When both tests at any selected pair are kept, the exact minimum Hamming distance of such a bank is the edge connectivity of its selected comparison graph with the root. For a difference set S there is one changed physical test per edge crossing the cut and possibly extra changes internally. The all-zero row and the indicator of a minimum cut side away from the root give no extra changes, so the bound is exact.

## A lower bound even for asymmetric banks

Correcting f adversarial errors requires distance k=2f+1. For each i consider two rows differing only there. At each neighbor j choose its bit to kill the difference on any *single* chosen pair sense. At a double probe exactly one sense fires. Hence the retained root test count at i plus the number of double neighbors must be at least k. Summing over i gives total probe count at least vk. With repetitions, each neighbor activates the smaller multiplicity of the two senses, so its twice-counted contribution is still at most what was paid for that pair. The same lower bound follows.

## Attainment and direct decoder

Keep all root tests. Place the v positions in a cycle of labels, and take both tests for each pair of cyclic distance at most f. This gives a 2f-regular interior comparison graph and exactly vk physical results. More generally any (k−1)-regular interior comparison graph works: a set of s≥k vertices already has k root edges, and a set of 1≤s<k has at least s(k+1−s)≥k cut edges after adding its root edges. Thus the distance is k, attained on singleton cuts.

For each i take its direct result and its 2f two-hop estimates. The estimate through j uses the root result at j and the XOR of the two measurements on ij. For a fixed i these k votes use disjoint physical tests. Consequently ≤f corruptions cannot overturn majority, and decoding takes O(v(f+1)) operations. This is valid for arbitrary bit strings and arbitrary old interior orientations. The full-boundary v² bank is necessary only if seeking its maximum intrinsically available distance.

## Replay

Checks real Pfaffian tests rather than evaluating the derived codewords directly; verifies exact distance and all error patterns up to radius f for ten old interiors at each size through six.

~~~js
function build(v,f,seed){
 const z=v+2,L=v,R=v+1,A=Array.from({length:v+3},()=>Array(v+3).fill(0)), probes=[];
 const set=(a,b,s)=>{A[a][b]=s;A[b][a]=-s;};
 for(let i=0;i<v+2;i++)set(z,i,1);
 set(L,R,1);
 for(let i=0;i<v;i++){
  set(L,i,1);set(i,R,1);probes.push([z,L,R,i]);
  for(let j=i+1;j<v;j++){seed=Math.imul(seed,1664525)+1013904223;set(i,j,seed>>>30&1?1:-1);}
 }
 for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)if(Math.min(j-i,v-j+i)<=f)probes.push([z,L,i,j],[z,R,i,j]);
 function read(mask){const s=i=>i<v&&((mask>>i)&1)?-1:1;
  return probes.map(([a,b,c,d])=>{
   const e=(i,j)=>A[i][j]*(i===z||j===z?1:s(i)*s(j));
   return +(Math.abs(e(a,b)*e(c,d)-e(a,c)*e(b,d)+e(a,d)*e(b,c))===3);
  });}
 function decode(y){const votes=y.slice(0,v),cnt=Array(v).fill(1);
  for(let i=v;i<probes.length;i+=2){const [,,a,b]=probes[i],u=y[i]^y[i+1];
   votes[a]+=u^y[b];votes[b]+=u^y[a];cnt[a]++;cnt[b]++;}
  return votes.reduce((m,x,i)=>m+(2*x>cnt[i]?1<<i:0),0);
 }
 return {probes,read,decode};
}
let tests=0;
for(let v=1;v<=6;v++)for(let f=0;2*f+1<=v;f++)for(let seed=1;seed<=10;seed++){
 const B=build(v,f,seed);
 if(B.probes.length!==v*(2*f+1))throw Error("size");
 const Y=Array.from({length:1<<v},(_,x)=>B.read(x));let min=Infinity;
 for(let x=0;x<Y.length;x++){
  for(let z=x+1;z<Y.length;z++)min=Math.min(min,Y[x].filter((a,i)=>a!==Y[z][i]).length);
  const y=Y[x].slice();
  function errors(k,j){if(B.decode(y)!==x)throw Error([v,f,seed,x]);tests++;if(!k)return;
   for(let a=j;a<y.length;a++){y[a]^=1;errors(k-1,a+1);y[a]^=1;}}
  errors(f,0);
 }
 if(min!==2*f+1)throw Error(["distance",min]);
}
console.log(tests);
~~~
