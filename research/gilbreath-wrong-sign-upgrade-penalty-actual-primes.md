# The fixed-bank upgrade penalty holds on actual consecutive primes

[Gauss's wheel upgrade theorem](./gilbreath-wrong-sign-span-optimal-bank-upgrade.md) finds optimal fixed second-bit sizes 4,7,10 at required read distances 1,2,3 with a trustworthy half-span mod 5 and one wrong comparison sign. A four-cell optimum cannot sit inside any ten-cell optimum, so an upgrade that keeps all reads costs at least 11. Mod 7 instead gives a nested optimum of sizes 4,7,9. **All these statements, including the upgrade penalty, hold on actual consecutive primes.**

The 67 mod-5 wheel disagreement masks have 33 inclusion-minimal masks, and the 45 mod-7 masks have 34. Every minimal mask in each bank has an explicit actual prime witness below. For a fixed bank M, an included disagreement mask U⊆V gives |M∩V|≥|M∩U|. Thus once every minimal mask is realized, the actual-prime and wheel feasible families agree for **every** required distance, not just their optimum cardinalities. All optimal banks and their containment relations transfer unchanged. The replay checks the prime starts and every intervening composite by exact trial division.

Each certificate record stores [mask, word1, word2, start1, start2]. The inherited wheel generator checks completeness of the antichains, and the solver recomputes actual lower bounds from the witnessed masks alone.

```js
function obs(row){
 let p=0,z=0,s=[],i=0,d=0,hit=-1;
 while(row.length){if(d&&hit<0&&row[0]>1)hit=d; for(const x of row){p|=(x&1)<<i;z|=((x>>1)&1)<<i++;} const a=row.slice(1).map((v,i)=>v-row[i]);s.push(...a.map(Math.sign));row=a.map(Math.abs);d++;}
 return {p,z,s,hit};}
const groups=new Map(),seen=new Set();
function go(x,w,k){if(w.length===7){let key=w.join('');if(seen.has(key))return;seen.add(key);let v={key,...obs(w)};if(!groups.has(v.p))groups.set(v.p,[]);groups.get(v.p).push(v);return;}
for(let h=1;h<=7;h++){let j=k+(h>4),y=x+2*h;if(j<=2&&y%3&&y%5&&y%7)go(y,[...w,h],j);}}
for(let x=1;x<105;x++)if(x%3&&x%5&&x%7)go(x,[],0);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
let hist={},pairs=[];for(const g of groups.values())for(let j=1;j<g.length;j++)for(let i=0;i<j;i++){let a=g[i],b=g[j];if(a.hit===b.hit)continue;let ds=a.s.flatMap((v,i)=>v===b.s[i]?[]:[i]);if(ds.length>2)continue;let n=pc(a.z^b.z);hist[ds.length+','+n]=(hist[ds.length+','+n]??0)+1;pairs.push({a:a.key,b:b.key,ds,n,mask:a.z^b.z,l:[a.hit,b.hit]});}


const sum=w=>[...w].reduce((n,x)=>n+Number(x),0);
function masks(m){return [...new Set(pairs.filter(x=>(sum(x.a)-sum(x.b))%m===0).map(x=>x.mask))];}
function banks(as,dist){
 let best=28,out=new Set([(1<<28)-1]),seen=new Set();
 function go(M){
   let k=pc(M);if(k>best||seen.has(M))return;seen.add(M);
   let A=0,D=0,C=1e9;for(const a of as){const d=dist-pc(a&M);if(d<=0)continue;
   const b=a&~M,n=pc(b);if(n<d||k+d>best)return;let cc=1;for(let j=0;j<d;j++)cc=cc*(n-j)/(j+1);
   if(cc<C){C=cc;A=b;D=d;}}
   if(!D){if(k<best){best=k;out.clear();}out.add(M);return;}
   function get(a,d,u){if(!d){go(M|u);return;}while(pc(a)>=d){const b=a&-a;a^=b;get(a,d-1,u|b);}}
   get(A,D,0);
 }
 go(0);return {best,all:[...out]};
}


const actual=[[5,[[901,"1363533","3343533",35541131,7658621],[4109124,"3363334","3343336",1875947,7689911],[2053704,"3336334","3334336",11697431,1825661],[193,"5643321","3643323",18128791,517571],[190,"3643543","3421323",18430781,7587773],[4015639,"3453123","1237323",683447,136847351],[24835,"1633543","3433543",642197,1255103],[4015732,"3237321","3213543",2341,12183631],[214668336,"3432457","3432673",43334177,4889243],[175803502,"2123132","2345154",113143,149100433],[220336193,"4543215","6543213",75630791,752251],[220336163,"4543237","2343213",8493941,13046923],[32080947,"2345343","4545123",15906949,39191],[386,"2124323","6364323",1165183,9068849],[172481048,"2124536","2126732",23053,75971257],[14497,"6335343","4335363",129897619,250673],[124137600,"2333736","6333732",74318077,22601069],[220325260,"6354212","2376212",2915281,16768207],[214458628,"6732343","2312343",40050707,29577997],[214458626,"6732343","2132343",40050707,15293947],[194185248,"3432312","3432376",77966387,595247],[194185232,"3432376","3432132",595247,13046927],[112269345,"5432151","3432135",8524699,15849497],[112269404,"3212373","3234531",2710921,26555647],[220336176,"3234326","3234542",362347,1043167],[217502278,"3231231","3451237",7133821,25349117],[4107409,"6333433","4333633",75401999,423083],[4109114,"2373215","2135435",4046443,132424177],[219980603,"2313212","4515432",1279,18770663],[220272736,"2331654","2331636",165938233,195338383],[3761801,"6334333","4336333",2851829,883170479],[175733084,"4512373","4534531",27464999,3098699],[30720614,"3435432","3215454",878153,84522301]]],[7,[[194185312,"3345631","3345613",1604081,14950337],[901,"1363533","3343533",35541131,7658621],[4109124,"3363334","3343336",1875947,7689911],[2053704,"3336334","3334336",11697431,1825661],[193,"5643321","3643323",18128791,517571],[4015639,"3453123","1237323",683447,136847351],[387,"3635343","5435343",11396173,16831603],[24835,"1633543","3433543",642197,1255103],[450,"3635343","3435345",11396173,25687217],[6562,"3635343","3435363",11396173,56170223],[4015732,"3237321","3213543",2341,12183631],[214668336,"3432457","3432673",43334177,4889243],[902,"3456433","3636433",961733,933210413],[220336193,"4543215","6543213",75630791,752251],[32080947,"2345343","4545123",15906949,39191],[172481048,"2124536","2126732",23053,75971257],[14497,"6335343","4335363",129897619,250673],[124137600,"2333736","6333732",74318077,22601069],[220325260,"6354212","2376212",2915281,16768207],[254,"6534213","6312435",136951,4117259],[214458732,"4512343","4534321",1069553,7025069],[214458738,"2312345","6512123",8654017,1459],[194185243,"3432312","1234512",77966387,8396777],[194189345,"3432156","5432136",6057173,258893623],[194185255,"5432132","3212156",752263,1861],[112269345,"5432151","3432135",8524699,15849497],[112269404,"3212373","3234531",2710921,26555647],[220336176,"3234326","3234542",362347,1043167],[4107409,"6333433","4333633",75401999,423083],[4109114,"2373215","2135435",4046443,132424177],[220272736,"2331654","2331636",165938233,195338383],[3761801,"6334333","4336333",2851829,883170479],[175733084,"4512373","4534531",27464999,3098699],[30720614,"3435432","3215454",878153,84522301]]]];
const isPrime=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true};
function exact(p,w){if(!isPrime(p))throw p;for(const c of w){const g=+c;for(let d=1;d<2*g;d++)if(isPrime(p+d))throw [p,d];p+=2*g;if(!isPrime(p))throw p;}}
for(const [m,A] of actual){
 for(const [M,u,v,p,q] of A){
  exact(p,u);exact(q,v);
  const a=obs([...u].map(Number)),b=obs([...v].map(Number));
  if(a.p!==b.p||a.hit===b.hit||a.s.filter((x,i)=>x!==b.s[i]).length>2||(a.z^b.z)!==M||(sum(u)-sum(v))%m!==0)throw [m,M,p,q];
 }
 const V=A.map(x=>x[0]);if(masks(m).some(M=>!V.some(U=>(U&M)===U)))throw [m,"uncovered wheel mask"];
 const b=[1,2,3].map(d=>banks(V,d)),[B1,B2,B3]=b.map(x=>x.all);
 const total=b.map(x=>x.best).join(),co=V.length;
 if(m===5){
  if(total!=="4,7,10"||co!==33||B1.some(a=>B3.some(c=>(a&c)===a)))throw [m,total,co];
  for(const [d,M] of [[1,135266433],[2,135270535],[3,135467463]])if(V.some(v=>pc(v&M)<d))throw [d,M];
  if(pc(135467463)!==11)throw "eleven";
 }else{
  if(total!=="4,7,9"||co!==34)throw [m,total,co];
  for(const [d,M] of [[1,4165],[2,135367],[3,151783]])if(V.some(v=>pc(v&M)<d))throw [d,M];
 }
}

```

The [actual raw-span frontiers](./gilbreath-width-seven-raw-span-optimal-adaptive-read-frontiers.md) instead force equality of tag colors using certain named unlike pairs. The [palindrome low-gap prefix](./chord-palindrome-balanced-complete-low-gap-prefix.md) similarly retains every minimal obstruction, but disjoint unit pairs make that collection simpler. The [fixed-cut bank](./dark-circle-forbidden-chords-sharp-half-density-bandwidth.md) illustrates why preserving a family of feasible physical reads is stronger than matching one optimum. These are cap-14 translated first-hit results, not claims at prime 2.
