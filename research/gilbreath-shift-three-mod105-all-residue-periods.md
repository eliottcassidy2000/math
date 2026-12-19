# All 105 wheel phases for depth-three Gilbreath chains

The [two certified phases](https://github.com/eliottcassidy2000/math/blob/4f7cf8096a6cbac809a880e1e04078a57b45a868/research/gilbreath-shift-three-mod105-two-certified-phases.md) extend to every threshold residue using a faster min-plus update. At B≥104 these are exact mod-105 wheel ceilings, not prime attainment. Every class has height rise 105 except classes 21, 51 and 80, which rise by 210 over respectively 83, 85 and 97 seams. The smallest slope is 83/210 at residue 21; the largest is 58/105 at residues 8, 23 and 68. In particular the joint residue 9 has slope 46/105, lower than either of the separate wheel bounds.

For each source state (a,p) and arrival prime residue q, let c be the minimum x+|z|+1 in the [seam recurrence](https://github.com/eliottcassidy2000/math/blob/497943c7a3c8d18920387aa82158768edc30b8e8/research/gilbreath-shift-three-mod15-exact-minplus-clock.md). Its transition cost to (a',q) is c+((a−a'−c) mod M). Set b=(a−c) mod M. For a fixed arrival q, a whole block of transitions is therefore c plus the minimum of f(a',q)+((b−a') mod M). This is b plus the smaller of two running minima: f(a',q)−a' for a'≤b, and f(a',q)−a'+M for a'>b. One forward and one backward pass compute the full block without a dense state-square update. Finding c also avoids scanning z: once x,q are set, the residue of z is unique since 2 is a unit, so use its least absolute representative. All numbers in the replay are exact integers.

The array below is indexed by B mod 105. Each entry is [preperiod, period, rise, exact ceiling at B=10500+residue]. A repeat of the normalized *full* vector verifies the period; the replay enumerates the initial costs to evaluate any B≥104.

```js
function wheel(B,M=105,K=400) {
 const gcd=(a,b)=>b?gcd(b,a%b):a,n=x=>(x%M+M)%M, P=[];
 for(let a=0;a<M;a++)if(gcd(a,M)===1)P.push(a);
 const F=P.length,u=new Uint8Array(M); for(const p of P)u[p]=1;
 const S=[],A=[],Q=[]; for(let l=0;l<F;l++)for(let a=0;a<M;a++)if(u[n(P[l]+2*a)]){S.push([a,P[l]]);A.push(a);Q.push(l*M+a);}
 const J=S.length,INF=1e7;const cs=new Int32Array(J*F),is=new Int32Array(J*F);
 for(let i=0;i<J;i++){
  const [a,p]=S[i];let off=i*F,c=Array(F).fill(INF);
  for(let x=0;x<M;x++)if(u[n(p+2*(2*a+B-x))]){
    let base=p+2*(3*a+3*(B-x));
    for(let j=0;j<F;j++){const z=n((P[j]-base)*((M+1)/2));const w=x+Math.min(z,M-z)+1;if(w<c[j])c[j]=w;}
  }
  for(let j=0;j<F;j++){if(c[j]===INF)throw Error("transition");cs[off+j]=c[j];is[off+j]=j*M+n(a-c[j]);}
 }
 let d=A.map(a=>a||M),tmp=new Int32Array(M*F),r=new Int32Array(M*F),seen=new Map(),seq=[];
 for(let i=0;i<=K;i++){
  let m=Math.min(...d),key=d.map(v=>v-m).join(",");seq.push(m);
  if(seen.has(key)){let [j,h]=seen.get(key),p=i-j,R=m-h,marks=0;for(let l=0;l<i;l++)if(seq[l]<=B)marks=Math.max(marks,l+(l>=j?p*Math.floor((B-seq[l])/R):0)+1);return [j,p,R,marks];}
  seen.set(key,[i,m]);tmp.fill(INF);
  for(let j=0;j<J;j++)tmp[Q[j]]=d[j]-A[j];
  for(let g=0;g<F;g++){let o=g*M,m=INF;for(let a=0;a<M;a++){m=Math.min(m,tmp[o+a]);r[o+a]=m+a;}
    m=INF;for(let a=M-1;a>=0;a--){r[o+a]=Math.min(r[o+a],m+M+a);m=Math.min(m,tmp[o+a]);}}
  d=S.map((_,j)=>{let off=j*F,w=INF;for(let g=0;g<F;g++)w=Math.min(w,cs[off+g]+r[is[off+g]]);return w;});
 }
 throw Error("no repeat "+B);
}
const table=[[11,44,105,4401],[9,53,105,5301],[23,53,105,5301],[20,45,105,4503],[12,49,105,4903],[56,51,105,5105],[35,42,105,4204],[12,49,105,4905],[32,58,105,5805],[47,46,105,4604],[34,45,105,4507],[45,53,105,5308],[14,48,105,4807],[17,54,105,5407],[27,52,105,5209],[44,43,105,4307],[35,51,105,5109],[10,52,105,5209],[51,46,105,4608],[6,50,105,5011],[21,50,105,5011],[12,83,210,4160],[20,50,105,5011],[17,58,105,5814],[7,45,105,4512],[16,45,105,4512],[37,51,105,5113],[14,47,105,4712],[8,53,105,5316],[19,52,105,5216],[29,44,105,4413],[14,50,105,5016],[13,52,105,5217],[10,46,105,4616],[18,50,105,5017],[15,51,105,5120],[17,42,105,4216],[24,49,105,4919],[18,55,105,5521],[22,45,105,4518],[41,47,105,4719],[19,52,105,5221],[23,46,105,4620],[16,57,105,5726],[52,52,105,5225],[8,42,105,4219],[11,51,105,5123],[30,54,105,5425],[17,45,105,4522],[19,50,105,5025],[54,49,105,4924],[9,85,210,4272],[31,50,105,5025],[13,55,105,5528],[15,48,105,4826],[31,45,105,4525],[22,51,105,5129],[16,47,105,4728],[39,54,105,5432],[59,50,105,5030],[17,44,105,4427],[14,50,105,5031],[35,52,105,5232],[53,45,105,4528],[8,51,105,5133],[17,50,105,5033],[29,42,105,4228],[54,49,105,4931],[34,58,105,5838],[22,48,105,4831],[33,45,105,4531],[27,53,105,5337],[22,45,105,4532],[18,51,105,5137],[10,52,105,5239],[32,45,105,4533],[18,52,105,5238],[40,53,105,5339],[20,45,105,4536],[19,50,105,5039],[9,97,210,4890],[21,43,105,4336],[21,51,105,5141],[33,56,105,5645],[15,47,105,4739],[53,44,105,4438],[34,51,105,5142],[23,46,105,4639],[13,53,105,5346],[41,52,105,5245],[5,43,105,4338],[17,50,105,5045],[45,52,105,5245],[12,45,105,4540],[25,48,105,4844],[26,50,105,5046],[35,44,105,4441],[25,49,105,4946],[33,55,105,5552],[21,46,105,4645],[42,45,105,4545],[15,50,105,5049],[14,46,105,4645],[16,55,105,5555],[30,53,105,5353]];
for(let i=0;i<105;i++){
 const got=wheel(10500+i);
 if(got.join()!==table[i].join())throw Error(i);
}
```
