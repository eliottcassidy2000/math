# Four generations: the minus Collatz rail attains its collar, the plus rail does not

A full eligible depth-four binary inverse tree has 31 distinct positive odd sites, all prime to 3. The ratio is largest site divided by smallest, including the interior and root. The sharp infimum on **3x+1** is **32768/27**, unattained. The sharp minimum on **3x−1** is **107755/89**, attained at root **133**. This is a local inverse-tree geometry, not a cycle exclusion. It extends [the depth-three collar](https://github.com/eliottcassidy2000/abstract-structures/blob/e5bb0ecadbd4c2f3c85f0273b80dbbe8588f7c8f/abstract-concepts/collatz-three-generation-eligible-fork-sharp-collar.md), where neither rail attains the common limit. The common limiting depth-four value agrees with [Weil's limiting recursion](https://github.com/eliottcassidy2000/math/blob/0da2be212d71d882917058e518c88957c51e78e8/research/weil-collatz-eligible-binary-tree-optimal-limiting-collars-depth-six.md).

Use forms (s z−σb)/81, with σ=+1 or −1. The possible slopes in these units are s=2^H·3^(4−d). Each b/s is nonnegative and at most 65/16, by summing 3^(j−1)/2^j for j=1,…,4. Hence for z≥65 any stencil with limiting ratio at least 1296 has actual ratio at least 1215 on either rail, already greater than 32768/27. The small roots z≤63 are tested directly against the larger target 32768/27. For each candidate smallest odd site m≤z this is a finite two-cheapest-child filter, even before enforcing distinct labels. Nothing survives.

For every stencil with slope ratio below 1296, the minimum slope is a possible integer at most 81 (the root slope). For each such choice lo, take hi=1296 lo−1 and propagate residues modulo 3^(5−d). The final division still retains the mod-3 eligibility read. Every eligible stencil is represented, and reflection of the initial residue sends the plus search to the minus rail. The replay finds 279 stencils, all with extremal slopes (54,65536); their plus root residues are 38,110,173,200 modulo 243. The unique low-slope vertex is the exponent-1 child, with b=27.

* Plus rail: at least one top-slope leaf has b<32768 for every surviving stencil. Its ratio to the exponent-1 child is strictly above 32768/27. Along an allowed progression all sufficiently large roots realize the stencil and approach that infimum. Distinct same-depth words cannot give the same affine form (dyadic prefix recovery), and different depths have different slopes.
* Minus rail: use the largest b among the top-slope leaves. Its ratio to the exponent-1 child is (65536 z+b)/(54z+27). If b≥32768, it is at least the limiting value and cannot win. Otherwise it increases with z, so it suffices to evaluate that lower bound at the first positive odd root in the residue class. The minimum occurs for the reflection of plus residue 110, at z=133 with b=11867. Evaluating all 31 forms confirms that the exponent-1 child is smallest, the marked leaf is largest, and every site is positive, odd, distinct, and eligible. Thus the bound is attained, not only approached.

The archived [square-sum port calculation](selberg-square-sum-25-reflection-integral-edge-transform.md) keeps the endpoint rather than just total weight; here we keep the highest affine leaf rather than just slope. The [inverse 0110 wrap](collatz-0110-inverse-seam-first-order-wrap-and-sharp-depth-eight.md) is another example of a sign/order choice not determined by the gap alone. The [swap-cube certificate](collatz-independent-swap-join-cubes-primitive-ternary-budget.md) supplies the related distinction between ordinary odd eligibility and an extra predecessor residue.

Exact replay (JS; all integers fall within safe precision):
```javascript

const D=4,P=[1,3,9,27,81,243];let lo,hi;
const memo=new Map();
function opts(d,h,v){
 if(v%3===0)return [];
 const s=2**h*P[D-d];if(s<lo||s>hi)return [];
 if(d===D)return [[]];const key=d+":"+h+":"+v;if(memo.has(key))return memo.get(key);
 let cs=[],out=[];
 for(let a=1;2**(h+a)*P[D-d-1]<=hi;a++){
  let n=2**a*v-1;if(n%3===0){let c=opts(d+1,h+a,(n/3)%P[D-d]);if(c.length)cs.push([a,c]);}
 }
 for(let i=0;i<cs.length;i++)for(let j=i+1;j<cs.length;j++)for(const x of cs[i][1])for(const y of cs[j][1])out.push([[cs[i][0],x],[cs[j][0],y]]);
 memo.set(key,out);return out;
}
function forms(t,s=81,b=0,w=""){
 return [[s,b,w],...t.flatMap(([a,k])=>forms(k,s*2**a/3,(b*2**a+81)/3,w+(w?",":"")+a))];
}
const out=[];
const seen=new Set(); const los=[...new Set(Array.from({length:5},(_,d)=>Array.from({length:8},(_,j)=>2**(d+j)*P[4-d])).flat().filter(x=>x<=81))];
for(lo of los){hi=1296*lo-1;memo.clear();for(let v=1;v<243;v++)for(const t of opts(0,0,v)){const key=JSON.stringify([v,t]);if(seen.has(key))continue;seen.add(key);
 const f=forms(t), low=f.filter(a=>a[0]===54), high=f.filter(a=>a[0]===65536);
 const mn=Math.min(...f.map(z=>z[0])),mx=Math.max(...f.map(z=>z[0]));out.push({v,t,low,high,mn,mx,forms:f});
}}
function actual(v,sig,m,d=0){
 if(v<m||27*v>32768*m||v%3===0)return false;if(d===4)return true;
 let c=0;for(let a=1;27*(2**a*v-sig)<=3*32768*m;a++){const n=2**a*v-sig;if(n%3===0&&actual(n/3,sig,m,d+1)&&++c===2)return true;}return false;
}
let small=[];for(const sig of [1,-1])for(let z=1;z<65;z+=2)for(let m=1;m<=z;m+=2)if(actual(z,sig,m))small.push([sig,z,m]);
if(small.length || out.length!==279 || out.some(k=>k.mn!==54||k.mx!==65536))throw Error('coverage');
let best=null;
for(const k of out){const bs=k.high.map(x=>x[1]), b=Math.max(...bs);
 if(Math.min(...bs)>=32768)throw Error('plus sign');
 if(b>=32768)continue;
 const r=243-k.v,z=r%2?r:r+243,n=65536*z+b,d=54*z+27;
 if(!best||n*best.d<best.n*d)best={n,d,z,k};
}
const vals=best.k.forms.map(([s,b])=>(s*best.z+b)/81);
if(best.z!==133 || Math.min(...vals)!==89 || Math.max(...vals)!==107755 || new Set(vals).size!==31 || vals.some(x=>!Number.isInteger(x)||x%2!==1||x%3===0))throw Error('witness');
console.log(best.z,Math.min(...vals),Math.max(...vals));
```
