# Bit-by-bit dyadic dials cut the verified octic reserve to 3,096

Start with the [published exact octic checker](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) and the [sixteen-site quartic-unit replacement](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-octic-two-shapes-smaller-sixteen-flip-unit-reserve.md). Instead of reserving up to eight copies *per sign* of each large base-16 place, reserve one switch per sign for each *binary* place. The same method reduces the large base-8 places in grade three. The key is to distribute the exponent over the lags rather than require that a single uniform dilation produce every power of two.

For grade k and bit d≥k(k−1)/2, write d−k(k−1)/2=ka+r with 0≤r<k. Take increasing exponents a,a+1,…,a+k−1 and increase the last r by one. The corresponding lags are distinct powers of two. The product ∏(z^(lag)−1) has exactly 2^k distinct signed sites, no collisions even before placement, no moment below k, and kth binomial moment equal to the product of lags, namely 2^d. The contiguous block of k binary places needs 2k switches including signs, compared with 2^k switches for one symmetric balanced-radix place. At grade four the large-place reserve is halved. Retain the original small grade-two/three stems and the two smaller quartic digit groups, where the distinct-power condition is not used.

On both frozen boards, direct verification against the original puncture polynomials passed:

| Shape | Seed | Reserved sites | Repair toggles | Final reversals |
|---|---:|---:|---:|---:|
| (16,320) | 0 | 3,096 | 660 | 45,070 |
| (32,192) | 3 | 3,096 | 644 | 40,926 |

The previous sixteen-site-unit pass reserved 4,824 sites, and used 1,092 and 1,040 repair toggles respectively. This saves **1,728 reserved sites** and **432 / 396 toggles**, not merely a smaller low-grade stencil. The 3,096 include the same four untouchable punctures (60 grade-one, 248 grade-two, 736 grade-three, 2,048 grade-four reserve sites). The repair inputs at grade four are −6,128,786,781,299,009 and 39,622,229,760,055,021, both odd. Fitting is rerun after all reservations. The table is not a lower bound or a solution of the prime-wall conjecture.

## Exact substitutions

1. Keep the source's unit check, then insert the smaller unit from the linked sixteen-site pass immediately before `const cases`:

~~~js
G[4]=[[36,54,72,76],[35,59,65,79]].flatMap((a,i)=>
 a.flatMap(j=>[[BigInt(79-j),1-2*i],[BigInt(79+j),1-2*i]]));
~~~

2. In `close`, replace the two nested reserve loops (after the helper `ker` and before `let C=Array`) by:

~~~js
 const cutoff=[0,0,2,3,8];
 const levels=k=>[
   ...Array.from({length:cutoff[k]/k},(_,i)=>[i*k,k]),
   ...Array.from({length:caps[k-1]-cutoff[k]+1},(_,i)=>[i+cutoff[k],1])
 ];
 for(let k=4;k>=1;k--)for(let [d,bits] of levels(k).reverse()){
   const f=2**d;
   const st=k===1?ker([f]):bits===1?(()=>{
     const n=d-k*(k-1)/2, a=Math.floor(n/k), r=n%k;
     if(a<0)throw Error("underdetermined dilation");
     return ker(Array.from({length:k},(_,i)=>2**(a+i+(i>=k-r?1:0))));
   })():G[k].map(([a,s])=>[2**(d/k)*Number(a),s]);
   if(st.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)!==BigInt(f))throw Error("delta");
   const A=Math.max(...st.map(a=>a[0])),num=1<<(bits-1);
   if(A>=b)return {bad:"span",k,d,A};
   for(let sign of [-1,1]){
     let off=(seed*(17+k+d)+37*sign+3700)%(b-A),list=[];
     for(let i=0;i<num;i++){
       let n=0;while(st.some(([j])=>reserved.has(j+off))){off=(off+1)%(b-A);if(++n>=b-A)return {bad:"placement",k,d,A};}
       const plan=st.map(([j,e])=>[j+off,e*sign]);list.push(plan);
       for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
       off=(off+1)%(b-A);
     }
     gadget[[k,d,sign]]=list;
   }
 }
~~~

3. In the repair loop, replace the old balanced-digit logic (through but not including `used.push`) by:

~~~js
   let q=rem[k], begin=String(q), entries=0;
   for(let [d,bits] of levels(k)){
     if(!q)break;
     let base=1n<<BigInt(bits), r=q%base;
     if(r<0n)r+=base;
     if(r>base/2n||(r===base/2n&&q<0n))r-=base;
     let sgn=r<0n?-1:1,num=Number(r<0n?-r:r);
     const B=gadget[[k,d,sgn]];
     for(let t=0;t<num;t++){for(const [j,e] of B[t]){put(j,e);repairs++;}entries++;}
     q=(q-r)/base;
   }
   if(q)return {bad:"digit cap",k,pre,begin,rem:rem.map(String),used};
~~~

4. Replace the final result block. Leave the direct coefficient check in place.

~~~js
const result=[close(0,32n,[14,29,42,55],0),close(1,32n,[14,29,42,55],3)];
const expected=[[3096,660,45070,"-6128786781299009"],[3096,644,40926,"39622229760055021"]];
for(let i=0;i<2;i++){
 const r=result[i], got=[r.reserved,r.repairs,r.flips,r.used[3][1]];
 if(String(got)!==String(expected[i]))throw Error(JSON.stringify(r));
}
console.log(result);
~~~

This is a bit-place construction in an integer Newton jet. It is not simply applying a modulo-2 test: the actual weights are powers of two, placed on nonreused physical slots, and exactness is checked over the integers. Higher grades could reuse the idea only after a new capacity/footprint check at the needed bit depths.
