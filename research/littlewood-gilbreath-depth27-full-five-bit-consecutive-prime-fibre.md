# The full five-bit seam on genuine consecutive primes at depth 27

Extend [Weil's actual depth-13 shores](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md) and the [arbitrary-defect weighted law](https://github.com/eliottcassidy2000/math/blob/0a429064525c543a768ce83e0919b8d47f13f265/research/littlewood-gilbreath-near-dyadic-all-defects-fault-budget.md) to P=32, s=5, d=27 and L=7. There are **32 actual 34-prime blocks** with the same normalized residue shores (little-endian integers 86 and 53), first-prime phase 1 mod 60, and every one of the 32 choices of the first five output parities. Each is verified using the literal absolute differences of (p−1)/2. The largest first prime among the exhibited blocks is 43,553,401.

The observed lane is seven cells, not a padded period of eight. Clean parity identification needs five binary reads and the first five suffice. **Even exact reads of all six other integer cells do not correct an erasure in the fourth cell:** the following two genuine windows have identical shores, phase, and identical six exact remaining cells.

| First prime | Last prime | Integer depth-27 lane |
|---:|---:|---|
| 36108421 | 36109049 | 0,0,0,0,0,1,0 |
| 356761 | 357229 | 0,0,0,1,0,1,0 |

The periodic difference is a paired phase flip at residues 3 and 7, but phase 7 is outside the measured lane. The missing mark remains indispensable even when the reports are full integers rather than parities. This is a finite bulk ambiguity, not a bound or counterexample for Gilbreath's leading wall.

## Sieve and direct witness replay

A segmented scan through 10^8 took all 35-prime windows, using enough of each prefix for L=5,6,7,8. It found respectively 8181, 23177, 1467 and zero full parity fibres (each key includes both indexed shores and the root mod60). The final up-to-three windows not long enough for 35 sites are outside this count for L<8. The second independent sieve keeps only the first full length-seven key (663661) and calculates the differences over the integers, then separately trial divides the whole interval of every witness. The proof of full realization is in the 32 exact certificates and does not depend on any absence claim.

```js
function census(N){
 const maxL=8,d=27,m=d+maxL,lim=2**m,block=2e6,pr=[],small=new Uint8Array(1+Math.floor(Math.sqrt(N)));
 for(let p=3;p<small.length;p+=2)if(!small[p]){pr.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
 const bits=Array.from({length:28},(_,j)=>j).filter(j=>(j&d)===j), Ls=[5,6,7,8], maps=Ls.map(L=>new Uint32Array(60*2**(2*L))), first=Ls.map(()=>null),count=Ls.map(()=>0);
 let raw=0,np=0,queue=new Int32Array(m),pos=0;
 for(let lo=3;lo<=N;lo+=block){
 let hi=Math.min(N,lo+block-1),a=new Uint8Array(((hi-lo)>>1)+1);
 for(let p of pr){if(p*p>hi)break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(!(j&1))j+=p;for(let b=(j-lo)>>1;b<a.length;b+=p)a[b]=1;}
 for(let j=0;j<a.length;j++)if(!a[j]){
  const p=lo+2*j;raw=Math.floor(raw/2)+((p>>1)&1)*(lim/2);queue[pos]=p;pos=(pos+1)%m;np++;
  if(np<m)continue;
  let w=raw>>>0,y=0;
  for(let k=0;k<5;k++){let z=0;for(let b of bits)z^=w>>>(b+k); y|=(z&1)<<k;}
  let phase=queue[pos]%60, tail=Math.floor(raw/2**d);
  for(let i=0;i<Ls.length;i++){
   const L=Ls[i], mask=(1<<L)-1,key=(((w&mask)<<L)|(tail&mask))*60+phase;
   const bank=maps[i],prev=bank[key];if(prev===4294967295)continue;
   bank[key]=prev|(1<<y);
   if(bank[key]===4294967295){count[i]++;if(!first[i])first[i]=[L,key,queue[pos],p];}
  }
 }
 }
 return {N,np,first,count};
}
const r=census(100000000);
if(JSON.stringify(r)!=="{\"N\":100000000,\"np\":5761454,\"first\":[[5,43501,3160621,3161149],[6,159707,12323567,12324077],[7,663661,43553401,43554103],null],\"count\":[8181,23177,1467,0]}")throw Error("scan");
function witnesses(){
const a=new Uint8Array(Math.floor(43554103/2)+1), D=27,L=7,key=663661;
for(let p=3;p*p<=43554103;p+=2)if(!a[p>>1])for(let j=p*p;j<=43554103;j+=2*p)a[j>>1]=1;
const t=Array(32).fill(null),q=new Int32Array(D+L);let k=0;
for(let p=3;p<=43554103;p+=2)if(!a[p>>1]){
 q[k%q.length]=p;k++;if(k<q.length)continue;let r=q[k%q.length];
 if(r%60!==key%60)continue;let x=0,y=0;
 for(let j=0;j<L;j++){x|=((q[(k+j)%q.length]>>1)&1)<<j;y|=((q[(k+D+j)%q.length]>>1)&1)<<j;}
 if((x*128+y)*60+r%60!==key)continue;
 let b=Array.from({length:q.length},(_,j)=>(q[(k+j)%q.length]-1)/2);const u=b.slice();
 for(let j=0;j<D;j++)b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 const c=b.slice(0,5).reduce((z,x,i)=>z|((x&1)<<i),0);
 if(!t[c])t[c]=[r,p,b];
}
for(const [r,p,v] of t){let u=[];for(let x=r;x<=p;x+=2){let ok=true;for(let j=3;j*j<=x;j+=2)if(x%j===0){ok=false;break;}if(ok)u.push((x-1)/2);}
 if(u.length!==D+L)throw Error("adjacency");for(let j=0;j<D;j++)u=u.slice(1).map((x,i)=>Math.abs(x-u[i]));if(u.join()!==v.join())throw Error("difference");}
return t;
}
if(JSON.stringify(witnesses())!=="[[36108421,36109049,[0,0,0,0,0,1,0]],[51361,51673,[1,0,0,0,0,0,1]],[3098341,3098789,[0,1,0,0,0,0,0]],[29055721,29056309,[1,1,0,0,0,1,1]],[10828621,10829201,[0,0,1,0,0,1,1]],[3319861,3320377,[1,0,1,0,0,0,0]],[95881,96269,[0,1,1,0,0,0,1]],[14389261,14389901,[1,1,1,0,0,1,0]],[356761,357229,[0,0,0,1,0,1,0]],[2625241,2625761,[1,0,0,1,0,0,1]],[21632641,21633253,[0,1,0,1,0,0,0]],[41900821,41901473,[1,1,0,1,0,1,1]],[2054761,2055197,[0,0,1,1,0,1,1]],[5263561,5263997,[1,0,1,1,0,0,0]],[723721,724117,[0,1,1,1,0,0,1]],[15036481,15036997,[1,1,1,1,0,1,2]],[4964461,4964893,[0,0,0,0,1,0,1]],[43553401,43554097,[1,0,0,0,1,1,0]],[8779621,8780173,[0,1,0,0,1,1,1]],[2128501,2128993,[1,1,0,0,1,0,0]],[42961,43397,[0,0,1,0,1,0,0]],[1900201,1900609,[1,0,1,0,1,1,1]],[6180661,6181229,[0,1,1,0,1,1,0]],[2808601,2809069,[1,1,1,0,1,0,1]],[34125361,34125929,[0,0,0,1,1,0,1]],[4160041,4160473,[1,0,0,1,1,1,2]],[1700761,1701269,[0,1,0,1,1,1,1]],[22225081,22225717,[1,1,0,1,1,0,0]],[31306081,31306549,[0,0,1,1,1,0,0]],[38308441,38308981,[1,0,1,1,1,1,1]],[11934781,11935361,[0,1,1,1,1,1,0]],[29368021,29368597,[5,5,1,1,1,0,1]]]")throw Error("trial witness");
```
