# Share the strict-height bank across all five nested Gilbreath prefixes

In the [aligned million-gap recursive certificate](https://github.com/eliottcassidy2000/math/blob/dd0ba9656f39c6bb398e52155df850e3ef944ad5/research/gilbreath-aligned-recursive-sparse-height-and-parity-certificate-million-prefix.md), keep the five prefix lengths, all shell depths, the early exact base, and the addressed parity tests unchanged. The extra height observations decrease from 14537 to **14366**.

Two modifications are exact. First, the five initial shells all have source row zero and cap 77. Their danger intervals must share a single physical bank, irrespective of the different target depths (10922,4332,1723,690,280). Merge the five interval lists by right endpoint and select the rightmost available strict position in the first uncovered interval. Equal-right intervals can be represented by the shortest one. This gives 324 measurements instead of five separate banks of 95. The packing dual proves 324 optimal for this first-stage joint positive-height problem (the sum of separate optima is not a lower bound). Independent replay of the shell schedules confirmed that no *other* odd-stage source depth is repeated across these prefixes.

Second, at any odd cap a target with even Pascal parity is below cap automatically. Omit those intervals before stabbing each shell. This saves another 20 selected observations at later source rows. The new separate tree counts before merging the five top banks are 2907,2907,2907,2907,2889; each still includes a 95-read top bank. After merging, the later height count 14042 plus the common 324 gives 14366. One bad XOR report among these selected bits can be corrected with 14380 XOR queries (14 auxiliary checks) and 43098 incidences using the previous weight-three shortened Hamming construction.

For verification the initial source cap, raw parity tape and named bit observations suffice as before; binary row 146 is not supplied. For selecting the measurements offline, the actual panel's separately checked binary row 146 justifies treating every parity-one cell as a strict height 1 once lookdown has advanced more than 146 rows. The code below reproduces the changed height portion; the final early exact base and the post-reset suffix tests are left identical to the linked certificate. This lowers the finite height bank, not the cost of obtaining all the raw inputs or renewing it for arbitrary prime prefixes.

## Exact replay (JavaScript)
```js
const P=16290089,N=1048576,S=new Uint8Array(P+1);
for(let i=2;i*i<=P;i++)if(!S[i])for(let j=i*i;j<=P;j+=i)S[j]=1;
const raw=new Uint8Array(N);
let v=3,m=0; for(let p=5;p<=P;p+=2)if(!S[p]){raw[m++]=(p-v)/2;v=p;}
if(m!==N||v!==P||raw.some(x=>x===0||x>77))throw Error("raw");
function advance(p,k){
 for(let m=1;m<=k;m*=2)if(k&m){
  let q=new Uint8Array(p.length-m);
  for(let i=0;i<q.length;i++)q[i]=p[i]^p[i+m];
  p=q;
 }return p;
}
let tops=[],later=0,rows=[],depths=new Set;
for(const z of [1048576,415949,165462,66256,26973]){
 let a=raw.slice(0,z).map(x=>x&1),d=0,K=Math.floor(z/96),count=0,top=0;
 for(let C=77;C>1;--C){
  if(C&1){
   let w=advance(a,K),m=-1,k=0;
   for(let i=0;i<w.length;i++)if(w[i]&&m<i){
    m=i+K; while(m>=i&&(d!==0?!a[m]:raw[m]===0||raw[m]===77))m--;
    if(m<i)throw Error("missing mark"); k++;
   }
   count+=k;
   if(d===0){top=k;tops.push({K,w});}
   else{if(depths.has(d))throw Error("shared later row");depths.add(d);later+=k;}
   a=w;d+=K;
  }else{
   let j=0,m=0;for(let x of a){if(x)j=0;else m=Math.max(m,++j);}
   a=advance(a,m);d+=m;
  }
 }rows.push([z,d,count,top]);
}
let q=-1,u=0;for(let r=0;r<N;r++){
 let l=-1;
 for(const {K,w} of tops)if(r>=K&&r-K<w.length&&w[r-K])l=Math.max(l,r-K);
 if(l>=0&&l>q){q=r;while(q>=l&&raw[q]===77)q--;if(q<l)throw Error("union");u++;}
}
if(JSON.stringify(rows)!=="[[1048576,415755,2907,95],[415949,165295,2907,95],[165462,66087,2907,95],[66256,26798,2907,95],[26973,11170,2889,95]]" || u!==324 || later!==14042)throw Error("counts");
console.log({rows,top:u,later,total:u+later});
```
