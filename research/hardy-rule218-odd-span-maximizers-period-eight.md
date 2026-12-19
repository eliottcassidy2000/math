# Odd-span Rule 218 maximizers: exact mod-eight census

For every odd occupied span n>=15, the number of translation-normalized mixed-parity seeds attaining the [sharp span delay](https://github.com/eliottcassidy2000/math/blob/15d50d2cd3a2bef996cd266eb0c2313969da52d4/research/hardy-rule218-sharp-finite-span-delay-all-widths.md) is **1, 2, 8, 22** for n≡**7, 1, 3, 5** modulo 8, respectively. Reflections are counted separately unless equal. The classification also specifies every maximizer from a short local test.

Put D=n−1, g=largest odd <=D/2, H=least odd >=(g+1)/2, and m=2H−3. Any maximal seed has closest opposite-parity gap at least m, because a smaller gap forces the first Rule 90 triple strictly before row H by the uniform nearest-gap theorem. Thus all odd seed sites are in [m,D−m]. If c and e are the first and last odd sites, every even site is in [0,c−m] or [e+m,D]. Indeed the forbidden radius-(m−1) intervals around the odd sites overlap, since D−2m<=6 and m>=7. The endpoints 0,D must be present. This reduces any maximizer to a left even set A, middle odd set O, and right even set B, including those endpoints.

Before row H no three-cell window can meet both exterior cones: their initial separation is at least 2m, and such a window requires separation <=2(H−1)+2=2H, while m>H for n>=15. Hence any first triple before H can be checked using just the ordered rails A/O or O/B. Each ordered subproblem has facing gap h>=m and first possible triple at row (h+1)/2, one tick after adjacency. For h>=m+2 this row is at least H. For h=m the possible first triple is at row H−1, which is even. By the [ordered-rail gate](https://github.com/eliottcassidy2000/abstract-structures/blob/c3d564b6a8a69d61cc7b030ae2ceddb6166a4877/abstract-concepts/rule218-separated-parity-rails-sharp-clock.md) it occurs precisely if an outward distance-two bit relative to either facing endpoint is occupied. Thus discard exactly the candidates with that bit present in either contact of gap m. Every remaining candidate survives through H−1, and the sharp width theorem forces a triple at H.

Increase n by 8. Both H and m increase (by 2 and 4), and shifting A by zero, O by four and B by eight bijects the candidates and preserves this gap/bit test. The four base spans 15,17,19,21 give counts 1,2,8,22. The verification below also checks actual Rule 90 at 132 witnesses through n=45. This is unrelated to predicting a Rule 30 stream; it is an exact family of finite public patterns.

~~~js

const J=g=>{const a=(g+1)/2;return a+(a%2===0);};
function candidates(n){
 const D=n-1,g=2*Math.floor((D-2)/4)+1,H=J(g),min=2*H-3;
 const mid=[];for(let p=min;p<=D-min;p+=2)mid.push(p);
 const winners=[];
 for(let m=1;m<2**mid.length;m++){
  const O=mid.filter((_,i)=>m>>i&1),L=[],R=[];
  for(let j=0;j<=O[0]-min;j+=2)L.push(j);
  for(let j=O.at(-1)+min;j<=D;j+=2)R.push(j);
  for(let x=1;x<2**L.length;x+=2)for(let y=2**(R.length-1);y<2**R.length;y++){
   const A=L.filter((_,i)=>x>>i&1),B=R.filter((_,i)=>y>>i&1);
   const a=A.at(-1),b=O[0],c=O.at(-1),e=B[0];
   function bad(gap,u,v){
    const d=(gap-1)/2;
    return d+1<H&&(((d+1)&1)!==+u||((d+1)&1)!==+v);
   }
   if(!bad(b-a,A.includes(a-2),O.includes(b+2))&&!bad(e-c,O.includes(c-2),B.includes(e+2)))winners.push([...A,...O,...B]);
  }
 }
 return {n,g,H,min,count:winners.length,winners};
}

const base=[1,2,8,22];
let count=0;
for(let i=0;i<16;i++){
 const {n,H,winners}=candidates(15+2*i);
 if(winners.length!==base[i%4])throw Error("count "+n);
 for(const row of winners){
  let r=row.reduce((s,k)=>s|(1n<<BigInt(k+H+4)),0n);
  let t=0;while(t<=H&&!(r&(r>>1n)&(r>>2n))){r=(r<<1n)^(r>>1n);t++;}
  if(t!==H)throw Error("time "+n+" "+row);
  count++;
 }
}
if(count!==132)throw Error("replay total");
~~~
