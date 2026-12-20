# Exact Euler label multiplicities and rank mod 16 still do not certify integer cooling

In the two-doubled 40-prime windows, it is possible to retain both eight-bit endpoint words, the full 32-label histogram, the initial prime residue mod 16, and the initial odd-prime rank mod 16 and still lose the integer apex. This strengthens the [earlier matched endpoint example](heraclitus-gilbreath-two-doubled-fixed-endpoint-words-heat.md) and the [600-million registered census](hardy-gilbreath-near-euler-registered-heat-census-600m.md).

| First prime | Last prime | Zero-based odd-prime rank | Cooling depth | Last three half-gap rows |
|---:|---:|---:|---:|---|
| 802,789,847 | 802,790,657 | 41,282,273 | never | [21,0,1] → [21,1] → [20] |
| 1,020,598,919 | 1,020,599,737 | 51,841,361 | 19 | [1,0,1] → [1,1] → [0] |

Both first primes are 7 mod 16 and both ranks are 1 mod 16 (rank zero starts at 3). Each has endpoint words 145 and 44, with the oldest bit in position zero. Labels 0 and 16 are absent; labels 11 and 13 occur twice; every other label occurs once. The order of the labels is not held fixed. Increasing either residue or rank precision from 16 to 32 separates this pair.

I trial-divided every odd integer in the two intervals, replayed their folds, and independently verified the rank using prime counts over distinct quotients. In the complete scan through 1,500,000,000 there were 4,674 two-doubled windows, 220 with nonbinary apices. The first closure with both endpoint words and rank mod 8 alone was at terminal prime 656,213,227. The table gives the first closure also retaining the initial prime residue mod 16; it happens to retain rank mod 16 and both sets of defect labels too. With rank mod 32 and initial residue mod 16, even before requiring the histogram, there was no hot/cold match through this cutoff. None of these interior comparisons bears directly on the leading column from 2.

## Small certificate

~~~js
function countPrime(n){const a=[],m=new Map();for(let l=1;l<=n;){const v=Math.floor(n/l);a.push(v);m.set(v,v-1);l=Math.floor(n/v)+1;}for(let p=2;p*p<=n;p++){if(m.get(p)===m.get(p-1))continue;const b=m.get(p-1);for(const x of a){if(x<p*p)break;m.set(x,m.get(x)-m.get(Math.floor(x/p))+b);}}return m.get(n);}
function certify(o) {const P=[];for(let p=o.p0;p<=o.p;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;} if(ok)P.push(p);}if(P.length!==40||P[0]!==o.p0||P[39]!==o.p)throw Error("prime interval");const x=P.map(p=>(p>>1)&1),read=j=>x.slice(j,j+8).reduce((s,v,i)=>s+(v<<i),0),labels=[];
 for(let j=0;j<32;j++){let b=x[j]^x[j+8];for(let r=1;r<=4;r++)for(let m=8-r,k=m;;k=(k-1)&m){b^=x[j+((r+k)%8)]<<r;if(!k)break;}labels.push(b);}
 const gaps=P.slice(1).map((p,i)=>(p-P[i])/2);let row=gaps,cool=null,tail=[];
 for(let d=0;row.length;d++){if(cool===null&&Math.max(...row)<=1)cool=d;if(row.length<=3)tail.push(row);row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));}
 const count=Array.from({length:32},(_,i)=>labels.filter(z=>i===z).length);
 return {p:o.p0,pmod32:o.p0%32,rank:countPrime(o.p0)-2,A:read(0),B:read(32),miss:count.flatMap((v,i)=>v===0?[i]:[]),double:count.flatMap((v,i)=>v===2?[i]:[]),labels,cool,tail,gaps};
}
console.log(certify({p0:802789847,p:802790657}));
console.log(certify({p0:1020598919,p:1020599737}));
~~~

## Census

Bits are read as (p>>1)&1; the 32 labels are the [Euler/Pascal lane labels](littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md). The six key variants in the replay are, in order: rank mod 8; then with initial prime mod 16; rank increased to 16; rank increased to 32; rank mod 8 and initial residue mod 16 plus the two missing labels; and that last key plus the two repeated labels. All include both full endpoint words and the two-doubled repeat shape. The third and sixth keys give the same displayed witness, which was checked against the joint marks directly. The prime sieve stores one bit per odd integer, about 94 MB at this cutoff.

~~~js
function sieve(N) {
 const c=new Uint8Array((N>>>4)+1); const marked=p=>!!(c[p>>>4]&(1<<((p>>>1)&7)));
 for(let p=3;p*p<=N;p+=2)if(!marked(p))for(let j=p*p;j<=N;j+=2*p)c[j>>>4]|=1<<((j>>>1)&7);
 const labels9=new Uint8Array(512);
 for(let w=0;w<512;w++){let b=(w^(w>>8))&1;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){b^=((w>>((r+j)&7))&1)<<r;if(!j)break}labels9[w]=b;}
 const ring=new Uint32Array(64), words=new Uint8Array(64), queue=new Uint8Array(32), hist=new Uint8Array(32);
 let k=-1,w=0,unique=0,triples=0,count=0,hot=0;
 const banks=Array.from({length:6},()=>new Map()), found=Array(6).fill(null);
 for(let p=3;p<=N;p+=2)if(!marked(p)){
   k++;ring[k&63]=p;w=(w>>1)|(((p>>1)&1)<<8);words[k&63]=w>>1;if(k<8)continue;
   const slot=(k-8)&31;if(k>=40){const z=queue[slot];if(hist[z]===3)triples--;if(--hist[z]===0)unique--;}
   const label=labels9[w];queue[slot]=label;if(++hist[label]===1)unique++;if(hist[label]===3)triples++;
   if(k<39||unique!==30||triples)continue;count++;
   let a=Array.from({length:39},(_,i)=>(ring[(k-38+i)&63]-ring[(k-39+i)&63])/2),d=0,cool=null;
   while(true){if(cool===null&&Math.max(...a)<=1)cool=d;if(a.length===1)break; a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));d++;}
   const A=words[(k-32)&63],B=words[k&63],p0=ring[(k-39)&63],rank=k-39;
   const miss=[],double=[];
   for(let z=0;z<32;z++){if(hist[z]===0)miss.push(z);if(hist[z]===2)double.push(z);}
   const record={p0,p,A,B,rank,cool,apex:a[0],miss,double};
   const heat=a[0]>1?1:0;if(heat)hot++;
   const keys=[[A,B,rank%8],[A,B,rank%8,p0%16],[A,B,rank%16,p0%16],[A,B,rank%32,p0%16],[A,B,rank%8,p0%16,...miss],[A,B,rank%8,p0%16,...miss,...double]];
   for(let i=0;i<keys.length;i++){const key=keys[i].join(), prior=banks[i].get(key)??[];if(!found[i]&&prior[1-heat])found[i]=[prior[1-heat],record];if(!prior[heat])prior[heat]=record;banks[i].set(key,prior);}
 }
 return {N,k,count,hot,found};
}
console.log(sieve(1500000000));
~~~
