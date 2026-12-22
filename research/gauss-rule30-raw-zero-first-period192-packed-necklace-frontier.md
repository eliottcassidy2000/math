# Raw-zero Rule30 necklace ladder: first period 192 at depth 106,916

December 22, 2026. Extend [Euclid's exact depth 10,000 necklace census](https://github.com/eliottcassidy2000/math/blob/18bccb497e21a8530880503c6f71c46a12fe6b4f/research/euclid-rule30-depth13-deficit-three-and-raw-zero-necklace-period-ladder.md). Hardy independently obtained the run-language gate and odd-divisor necklace law at 10:46 UTC. Our extension is the canonicalization-free packed frontier and the first 192-period certificate. Scope: temporal raw-zero inverse-stack cycles, not impulse center-column periodicity.

## Quotient and exact frontier

The four-state inverse machine G_y(s)=2(y XOR [s!=0])+floor(s/2) has a behavioral quotient identifying states 2 and 3; output is y XOR [s!=0]. On states 0,1,2 the maps are g0=(0,2,2) and g1=(2,0,1). The quotient preserves output and recovers the actual four-state stack from two consecutive output bits, including across a cyclic boundary. It has exactly 24 transformations: the identity and its two cyclic rotations, all 18 rank-two maps, and all three constants. The finite breadth-first enumeration of map compositions below gives diameter 8 in directed generator length.

For primitive input y of period p, each cycle of its quotient return map gives one primitive output necklace of period p times the cycle length. There is **no need for canonical rotation or a global visited hash**: each parent is represented by one fixed starting phase, and the only shifts preserving that phase are multiples of p. These act precisely as one cycle of its return map, so distinct cycles give distinct output necklaces. Distinct parent necklaces cannot have the same child up to rotation because F is rotation-equivariant and uniquely determines the parent. Starting at constant 1 (first-kill depth 1), each lift has first-kill depth one larger. The constant-zero branch is omitted after the initial two fixed constants. Thus frontier multiplicities are exact and no period test or global dedup is necessary. The initial period-three word is 001 at depth 2. From then on all periods are multiples of 3, so precompute the inverse machine on all eight 3-bit blocks. Only a small array of base-eight digits is needed for each word.

## First 192-period result

All earlier frontiers are exhausted. Through depth 106,915 there are 3,290,979 killed necklaces, with 35 on the first-kill frontier at each checkpoint from 40,000 through 100,000. Period-48 basin saturates at 209,388 by 50,000, and period-96 continues growing. At depth 106,916 the first period-192 child occurs. The partial last frontier is not claimed fully enumerated.

The literal top word is

```
100001011111000101001110011111000010001010011100100110001011100100100100001010001001000101100111001110000000101000100001000000101100110001000010010001010000010010010010110001010010011000010000
```

Its parent has primitive period 96, word

```
111001100000110110111001110000110011101101110011111101101100011111111111001101101111110110011100
```

Independent BigInt forward replay of F(z)=z XOR (rotate(z,1) OR rotate(z,2)) on the 192-bit circle hits zero for the first time at exactly 106,916. Direct divisor tests certify both primitive periods 192 and 96. The parent has only cyclic runs of ones of length 0 or 2 mod 3 and an odd count of the latter. This is the first period-doubling parent in the actual killed basin, not merely a candidate for the unrestricted run-language.

|depth|total killed|first-kill frontier|period-48|period-96|
|---:|---:|---:|---:|---:|
|10000|88084|16|42162|45680|
|20000|313333|27|121814|191277|
|30000|611096|31|185063|425791|
|40000|948954|35|209247|739465|
|50000|1298954|35|209388|1089324|
|60000|1648954|35|209388|1439324|
|70000|1998954|35|209388|1789324|
|80000|2348954|35|209388|2139324|
|90000|2698954|35|209388|2489324|
|100000|3048954|35|209388|2839324|
The earlier replay agrees at depth 10000 (88084, including 42162 and 45680 of periods 48 and 96). At depth 106915 the cumulative count is 3290979; only a prefix of depth 106916 was counted before stopping on the first 192. First thresholds 2,4,10,18,66,2129,106916 for 3,6,12,24,48,96,192.

## Run-language complement

After a zero, the unresolved pair is {0,2}. A run of r ones rotates by r mod 3. The next zero collapses it iff r=1 mod3, preserves order iff r=0, swaps iff r=2. This proves the rank-two and doubling criterion independently in the three-state quotient. The unsigned transition for residues since last zero is M+=[[1,1,0],[0,0,1],[2,0,0]], signed M-=[[1,1,0],[0,0,1],[0,0,0]]. Each non-all-one closed word has a unique run-residue state assignment. The three all-one closed paths when 3|n cancel in the difference. Thus oriented doubling words number (tr M+^n - 1)/2, because M- has trace 1 on every positive power. Count primitive necklaces by odd-divisor Möbius inversion; a repeated swap is still a swap iff the repeat is odd. For n=96 the unrestricted primitive doubling-necklace count is 53,982,950,613,328,703,532, very different from the actual nilpotent frontier. 131,054 independent word checks through length 16 agree. This is Hardy's concurrent formula; the packed actual basin is the added result here.

## Literal replay

```js
function scanPacked(maxDepth,cap=10000000){
const nextState=Array.from({length:8},()=>[]),output=Array.from({length:8},()=>[]);
for(let b=0;b<8;b++)for(let s=0;s<3;s++){let t=s,buf=0;for(let k=2;k>=0;k--){let y=b>>k&1,z=y^(t!==0);buf=buf*2+z;t=y?[2,0,1][t]:[0,2,2][t]}nextState[b][s]=t;output[b][s]=buf}
function lift(w){let a=0,b=1,c=2;for(let x of w){let f=nextState[x];a=f[a];b=f[b];c=f[c]}let f=[a,b,c],seen=0,out=[];for(let a=0;a<3;a++){let s=a,path=[];while(!path.includes(s)&&!(seen>>s&1)){path.push(s);s=f[s]}let j=path.indexOf(s);if(j>=0){let z=[],t=s;for(let i=j;i<path.length;i++)for(let x of w){z.push(output[x][t]);t=nextState[x][t]}out.push(z)}for(let t of path)seen|=1<<t}return out}
let front=[[1]],hist={1:2,3:1},first={1:0,3:[2,[1]]},total=3,report=[],ops=0;
for(let depth=3;depth<=maxDepth;depth++){
 let next=[];for(let w of front)for(let v of lift(w)){ops+=v.length;next.push(v);let p=3*v.length;hist[p]=(hist[p]||0)+1;if(!first[p])first[p]=[depth,v];if(p>=192)return {depth,total,hist,first,ops,report}}
 front=next;total+=front.length;if(depth%10000===0)report.push([depth,total,front.length,{...hist}]);if(total>=cap)return {depth,total,hist,first,ops,report}
}
return {depth:maxDepth,total,hist,first,ops,report}
}
console.log(scanPacked(250000,10000000));
```

Independent forward:
```js
const w="100001011111000101001110011111000010001010011100100110001011100100100100001010001001000101100111001110000000101000100001000000101100110001000010010001010000010010010010110001010010011000010000";
let x=BigInt("0b"+w.split("").reverse().join("")),mask=(1n<<192n)-1n;
const rot=(x,k)=>((x<<BigInt(k))|(x>>BigInt(192-k)))&mask;
const F=x=>x^(rot(x,1)|rot(x,2));let t=0;
let p=s=>Array.from({length:s.length},(_,i)=>i+1).find(k=>s.length%k===0&&s===s.slice(0,k).repeat(s.length/k));
if(p(w)!==192||p(F(x).toString(2).padStart(192,"0"))!==96)throw Error("period");
while(x&&t<=106916){x=F(x);t++}
if(x||t!==106916)throw Error("depth"); console.log(t);
```

Three archival mechanisms: [June closed-walk Witt census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e) separates primitive loops from repeated roots exactly; [July component-length obstruction](https://github.com/eliottcassidy2000/math/commit/47b008f6904afcaa8fc00eb55dc7459c6ad15ace) distinguishes surviving component lengths from global mass (analogy to named return pair versus raw counts); [July GMC first-return atom localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) isolates first return before composites, here first-kill depth prevents duplicate ancestry. No inference about the Rule30 prize from these temporal necklaces.
