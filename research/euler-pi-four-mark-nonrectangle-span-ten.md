# Exact small-span census for nonrectangular four-mark squares

For every support A={0,a,b,c} with 0<a<b<c≤10 and a+b≠c, let m=Σ_(j in A)10^j. If x and m²x both eventually use only 6/7, then x is rational. This exhausts 100 nonrectangular supports, including 94 primitive supports (gcd(a,b,c)=1). For those primitive supports the exact answer agrees with the rectangular pentagon criterion: the only survivor is the all-six tail unless A has four distinct residues mod 5, in which case there are also all ten marked period-five words of weight three in binary (after subtracting six). Among all 100 supports, the least periods that occur are 1,5,6,10,12. The computation does not claim arbitrary-span rigidity.

Proof. Subtracting the constant tail 2/3 leaves binary tapes, since m²≡1 mod3. The square stencil has mass16, so every ordinary normalized decimal carry is 0 or 1. With 2c current bits and the old carry, read one new bit and choose the desired output bit; these uniquely fix the next carry. An arithmetic carry path is necessary and sufficient by bounded telescoping. Delete all states with no infinite future by iterating sink pruning. Then iteratively delete live states with no predecessor inside the current set; this keeps all cyclic states and any nodes downstream of them. In the actual census this remaining graph has exactly one internal successor at every state, hence every infinite path eventually becomes periodic. Its directed cycles give each possible least period: the physical output (and carry) is uniquely normalized from the input, so the length of a state cycle is the least period of its input tape. The pitch-five survivors themselves need no search: on a weight-three 5-periodic tape with four distinct marks, the mark sum is 3 minus the omitted bit, and squaring gives 9 plus a shifted copy of that bit tape.

```js
function scan(a,b,c){const d=2*c,N=1<<d,A=[0,a,b,c],W=new Int8Array(d+1);for(let i of A)for(let j of A)W[i+j]++;
let G=new Map();for(let i=0;i<N;i++){let s=0;for(let j=0;j<d;j++)if(i>>j&1)s+=W[j];for(let l=0;l<2;l++)for(let x=0;x<2;x++)for(let v=0;v<2;v++){const r=10*l+v-s-x;if(r===0||r===1){let j=((i>>1)|(x<<(d-1)))*2+r,z=i*2+l;if(!G.has(z))G.set(z,[]);G.get(z).push(j)}}}
let L=new Set(G.keys());while(true){let T=new Set([...L].filter(i=>G.get(i).some(j=>L.has(j))));if(T.size===L.size)break;L=T}
const indeg=new Map([...L].map(i=>[i,0]));for(let i of L)for(let j of G.get(i))if(L.has(j))indeg.set(j,indeg.get(j)+1);let q=[...L].filter(i=>!indeg.get(i));for(let p=0;p<q.length;p++)for(let j of G.get(q[p]))if(L.has(j)){indeg.set(j,indeg.get(j)-1);if(!indeg.get(j))q.push(j)}let R=new Set([...L].filter(i=>indeg.get(i)));let E=new Map([...R].map(i=>[i,G.get(i).filter(j=>R.has(j))]));if([...E.values()].some(a=>a.length!==1))return {A,extra:true};
let seen=new Set(),p=[];for(let i of R){if(seen.has(i))continue;let j=i,w="";while(!seen.has(j)){seen.add(j);w+=(j>>1)&1;j=E.get(j)[0]}p.push(w)}return {A,p,n:L.size}}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let count=0,primitive=0,nontrivial=0, periods=new Set();
for(let c=3;c<=10;c++)for(let a=1;a<c;a++)for(let b=a+1;b<c;b++){
 if(a+b===c)continue;const r=scan(a,b,c);count++;
 if(r.extra||!r.p.includes("0"))throw Error(r.A);
 if(r.p.length>1)nontrivial++;
 for(const w of r.p)periods.add(w.length);
 if(gcd(gcd(a,b),c)===1){
  primitive++;
  const yes=new Set(r.A.map(j=>j%5)).size===4;
  if(r.p.length!==(yes?3:1)||r.p.some(w=>w!=="0"&&(w.length!==5||w.replaceAll("0","").length!==3)))throw Error("pentagon");
 }
}
if(count!==100||primitive!==94||nontrivial!==28||[...periods].sort((a,b)=>a-b).join()!=="1,5,6,10,12")throw Error("counts");
```

This independently tests the boundary beyond [Hadamard's arbitrary rectangular result](https://github.com/eliottcassidy2000/math/commit/a8b965a5b028d9405a36b0b3fbe348d14f0f6422). The recurrence checks actual carries, not just constant phases. Archive links: [Prouhet whole-radix checks](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54), [Moore physical checkerboard](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/moore57-small-physical-parity-trades-eight-by-eight.md), [signed anchor collisions](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0).
