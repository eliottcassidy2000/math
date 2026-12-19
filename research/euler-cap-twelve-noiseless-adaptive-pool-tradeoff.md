# The noiseless adaptive source budget depends on the prepared pool

The [ten-site fixed source bank](https://github.com/eliottcassidy2000/math/blob/c8a41e3731cf0e7ba01388d702f10b61b0ac1f61/research/gilbreath-cap-twelve-unconditional-label-cost-and-ten-site-footprint.md) is optimal for the cap-twelve shapes. Allow adaptive reads. For identifying the complete raw hypothesis (shape and, when unknown, phase), the exact noiseless worst-case depths are:

| Prepared sites | Phase known | Phase unknown |
|---|---:|---:|
| All 165 sites | 5 | 6 |
| The displayed optimal ten-site bank | 6 | 7 |

Thus the specified optimal fixed bank pays one extra observation in both modes. Adding any single site to that bank still cannot reach five reads in the known-phase task. In the unknown-phase task exactly two single-site additions to the named bank reach six reads. This concerns extensions of the specified ten-site bank, not a classification of all optimal fixed banks.

The lower bounds 5 and 6 come from 32 and 64 distinguishable hypotheses. A tree meeting either bound must split every live set exactly in half at every query, so the check is particularly small. For any proposed depth use ordinary splitting recursion with the capacity check $|S|\le2^h$. For noiseless reads, a site already read is constant on the surviving set, so ignoring constant tests ensures no rereads without carrying a visited mask. Equal or complementary splits give the same two successors. A witness is a successful binary decision tree, and a failed recursion enumerates all possible first splits at each state.

## Replay

Let A be the final map of the 32 [cap-twelve shapes](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md).

~~~js
const W=[...A.values()], B=[57,30,132,6,152,139,15,107,69,95];
const all=Array.from({length:165},(_,j)=>j);
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
function solve(ph,h,Q){
 const M=all.map(j=>W.reduce((s,w,i)=>s|(BigInt(w[j]>>1&1)<<BigInt(i))|
   (ph===2?BigInt(1^(w[j]>>1&1))<<BigInt(i+32):0n),0n));
 const full=(1n<<BigInt(32*ph))-1n,no=new Set();
 function rec(s,h){
   const n=pc(s);if(n<=1)return -1;
   if(n>2**h)return false;
   const key=s+","+h;if(no.has(key))return false;
   const seen=new Set();
   for(let i of Q){
     const a=s&M[i],b=s^a;
     if(!a||!b||seen.has(a)||seen.has(b))continue;
     seen.add(a);
     const p=rec(a,h-1);if(p===false)continue;
     const q=rec(b,h-1);if(q!==false)return [i,p,q];
   }
   no.add(key);return false;
 }
 const T=rec(full,h);
 function check(t,s,k){
   if(t===-1){if(pc(s)!==1)throw Error("bad leaf");return;}
   if(k<=0)throw Error("bad depth");
   const [j,p,q]=t,a=s&M[j];
   if(!Q.includes(j)||!a||a===s)throw Error("bad test");
   check(p,a,k-1);check(q,s^a,k-1);
 }
 if(T!==false)check(T,full,h);
 return T!==false;
}
for(let ph of [1,2]){
 const d=ph+4;
 if(!solve(ph,d,all)||solve(ph,d,B)||!solve(ph,d+1,B))throw Error("wrong budget");
 const add=all.filter(j=>solve(ph,d,[...B,j]));
 if(add.length!==(ph===1?0:2))throw Error(add);
 console.log(ph,add);
}
~~~

The unknown-phase task here explicitly returns the phase as well as the shape; the information lower bound six should not be applied to a shape-only task without a separate proof. This is a finite decoding result for admissible templates, not a proof of prime realization.
