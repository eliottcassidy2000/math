# The four-hole octic onset has large translation families

At width 2^20, the two exact four-hole solutions are not isolated placements. With the same lone masks as in the [exact onset proof](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md), there are verified frozen solutions at **every** following hole start a (step 32).

| Gaps | Hole starts a | Number of placements | Distinct subsets per placement, lower bound |
|---|---|---:|---:|
| (16,320) | 76,288 to 117,248 | 1,281 | binom(1280,640) |
| (32,192) | 80,384 to 113,152 | 1,025 | binom(1024,512) |

Concurrently, [Erdős’s neutral end blocks](https://github.com/eliottcassidy2000/math/blob/22491a9d92ecd160506bac496642d3d061603873/research/gilbreath-octic-onset-neutral-guards-876-exact-translates.md) certify both parities by noncyclic translation in steps of 64. This cyclic construction certifies wider even intervals in steps of 32 and adds independent balanced 16-block orientations. These are certified intervals, not the set of all viable placements. The total flips remain 45,070 and 40,926, respectively. No slab-quota constraint is asserted after rotation, and none of these placements is a prime-gap tape.

## Translation with a neutral wraparound

Write W=X^8 and b=131072. In the pair-slot polynomial Q(W), a regular pair contributes a signed monomial, while the four hole-touched slots are absent. The whole regular-pair contribution to the original probe is Q times D(X)=(1−X)^3(X^4−1), which has order four at X=1. The hole and lone terms translate by W^t if the hole start a changes by 2t.

Place 32-slot Thue–Morse words along both the head and tail of the board, before fitting the fractional slabs and reserving the digit switches. The guard lengths in pair slots are 10,240 at both ends for (16,320) and 8,192 at both ends for (32,192). Refit the free slab densities after subtracting the selected guard positions and the already selected sides of the digit switches. The recorded rational choices for the three fixed slab weights (signed weights, denominator 512) are (−472,−472,−472) and (−509,−509,398); the five other weights are solved exactly. The repair uses 1,352 and 1,402 toggles, respectively. All switches avoid the guards.

Cyclically rotate the entire pair-slot word by a multiple t of 16 with |t| within the guards. Hole slots move without wrapping. The wraparound discrepancy between the new pair polynomial and W^t Q(W) is the wrapped tail/head polynomial times W^t(W^(-b)−1) or W^t(W^b−1). The boundary part consists of whole 16-slot Thue–Morse words, each divisible by (W−1)^4. The wraparound multiplier contributes **one more zero**, so the discrepancy vanishes through binomial grade four. Multiplication by D makes it vanish through degree eight in X−1. This is why the translation step is 16 pair slots, not 32.

The 32-slot guards originally have opposite signs on the two 16-slot halves. More generally choose *any* balanced assignment of signs to the 16-slot blocks of the two guards together. Each such block is a translate of the same order-four word, so its grade-four coefficient does not depend on position. Equal numbers of each orientation keep that coefficient zero. Lower grades already vanish separately. Hence all balanced assignments preserve the exact probe and the flip count before and after rotation. Assignments give distinct subsets of physical slots.

## Replay

Pass a local copy of the pinned onset Markdown as the first filename to this JavaScript. This edits its in-memory replay only; it does not change the original file. The seed 719 or 3291 only sets the deterministic switch placement. The extra audit checks both endpoints and three central placements with a non-original balanced orientation.

```js
const original=require("node:fs").readFileSync(process.argv[2],"utf8");
const base=original.split("\x60\x60\x60js\n")[1].split("\n\x60\x60\x60")[0];
let src=base.slice(0,base.indexOf("const result="))
 .replace("seed=0)","seed=0,Lguard=0,Rguard=0,check=true,override=null)")
 .replace(" h=48384n;"," h=48384n,K=override?512n:8n,wr=override??w;")
 .replace("function ker(d)","if(Lguard%32||Rguard%32)throw Error('guard alignment');\n for(let j=0;j<b;j++)if(j<Lguard||j>=b-Rguard){if(hole.has(j))throw Error('guard touches hole');reserved.add(j);if(pop(j%32)%2)init.add(j);}\n function ker(d)")
 .replace("=>16n*a-fix","=>2n*K*a-fix").replace("(8n+w[j])*C","(K+wr[j])*C")
 .replace("D=16n*v*sgn","D=2n*K*v*sgn").replace("(8n+w[i])*v*sgn","(K+wr[i])*v*sgn")
 .replace("return {x,z,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};\n}",
          "return {x,z,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size,selected,Lguard,Rguard};\n}");
const auditSource="function audit(record,shift,invert=false){\n const {selected,x,z,m,Lguard,Rguard}=record;\n const flips=new Set(selected);\n const guards=[...Array.from({length:Lguard/16},(_,i)=>16*i),...Array.from({length:Rguard/16},(_,i)=>b-Rguard+16*i)];\n if(invert)for(let i=0;i<guards.length;i++)for(let r=0;r<16;r++){\n  const j=guards[i]+r, sign=(i<guards.length/2?1:-1)*(pop(r)%2?-1:1);\n  if(sign<0)flips.add(j);else flips.delete(j);\n }\n const jshift=j=>(j+shift+b)%b;\n const translated=new Set([...flips].map(jshift));\n const a=96768+2*shift, holes=[0,x,z,x+z].map(j=>j+a), lone=holes.map(j=>j^1), hh=new Set(holes.map(x=>x>>1));\n if(translated.size!==selected.size||[...hh].some(j=>translated.has(j)))throw Error(\"not distinct\");\n let R=Array(5).fill(0n);\n for(let j=0;j<b;j++)if(!hh.has(j))for(let k=0;k<5;k++)R[k]+=(translated.has(j)?-1n:1n)*ch(8*j,k);\n const H=k=>k<0?0n:holes.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);\n const L=k=>k<0?0n:lone.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);\n for(let k=0;k<=6;k++){\n   let v=2n*H(k)+H(k-1)-L(k-1);\n   for(let r=1;r<=4&&r<k;r++)v-=ch(4,r)*R[k-r-1];\n   if(v)throw Error(\"translated probe\");\n }\n return [a,shift,invert,translated.size];\n}";
const {close,audit}=new Function(src+auditSource+"return {close,audit};")();
for(const [i,l,r,s,w,f] of [
 [0,10240,10240,719,[-472n,-472n,-472n],45070],
 [1,8192,8192,3291,[-509n,-509n,398n],40926]
]){
 const c=close(i,32n,[14,14,13,13],s,l,r,true,w);
 if(!c||c.bad||c.flips!==f)throw Error("bad base witness");
 for(const t of [-l,-16,0,16,r])console.log(audit(c,t,true));
}
```

## Transfer notes

The [eventual neutral padding](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) keeps a joint jet unchanged by adding neutral blocks; here the wrapped quotient itself pays a zero, allowing smaller boundary words. The [adjacent-exchange atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-exchanges-keeping-slab-quotas.md) motivates physically reserved disjoint positions, not formal repeated coordinates. The [nonic exclusion](https://github.com/eliottcassidy2000/math/blob/f8f6c0eb9c41ee7df2bddd36e7e152e6e8b4146c/research/littlewood-gilbreath-four-hole-nonic-exclusion-through-2097152.md) is not contradicted: the extra wrap zero repairs the boundary only, and does not give the base polynomial a new vanished coefficient.
