# Untouched prime windows: mod-4, equal ceiling, different first cooling

**Finite exact.** [Hardy's omitted-prime pair](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) has a one-site reflection. The [untouched parity witnesses](https://github.com/eliottcassidy2000/math/blob/2442103b9cfc03285d99d745de1b37faa0f72368/research/littlewood-gilbreath-untouched-window-cooling-alias.md) match both ceilings; the [mod-16 four-site diagram](https://github.com/eliottcassidy2000/math/blob/f78ccae7a76cdbfff740093c90cd97fefff1e69b/research/erdos-gilbreath-untouched-prime-cooling-alias-and-overlap-rank.md) matches the old histogram but not the new maximum. The following two local pairs achieve the distinct intersections of these features.

The first pair ends at 392059 and 3376369. Read the last 15 half-gaps before each endpoint and append its actual immediate successor, 392069 or 3376379. Both appended half-gaps are 5.

```
old A: 3 7 6 2 1 1 1 0 0 1 1 0 1 1 0
old B: 3 7 2 2 1 1 1 0 0 1 1 0 1 1 0
new A: 5 2 5 1 1 0 1 0 0 0 1 0 0 1 0 0
new B: 5 2 5 3 1 0 1 0 0 0 1 0 0 1 0 0
```

The sole old disagreement (zero-based depth 2) preserves the labeled hot mask, full mod-4 row, the first two exact heights and the last entry. Old maximum 7 and new maximum 5 are equal. First cooling is at appended depth 3 versus 4. The common arrival 5 goes to 1 or 3, with old midpoint 2 merging them the very next step. This is a one-site integer ambiguity on **unmodified consecutive-prime windows**, not an equality of complete histories.

The second pair ends at 421303 and 1415497. Read the last 12 half-gaps and append 421313 or 1415507, again half-gap 5.

```
old A: 12 9 4 8 3 2 1 0 0 1 1 0
old B: 12 9 8 4 3 2 1 0 0 1 1 0
new A:  5 7 2 2 6 3 1 0 0 0 1 0 0
new B:  5 7 2 6 2 1 1 0 0 0 1 0 0
```

The swap adds equality of the entire old height histogram. New maximum 7 and old maximum 12 also agree. First cooling is at appended depth 6 versus 5. This pair does **not** claim equality of the input-gap multiset or prime span. New depths use the convention that old depth j is compared with new depth j+1.

## Independent verification

```js
const prime=n=>{
 if(n<2)return false;
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;
 return true;
};
function make(p,k){
 if(!prime(p))throw Error("endpoint");
 let q=p+1;while(!prime(q))q++;
 let w=[p];
 for(let n=p-1;w.length<=k;n--)if(prime(n))w.unshift(n);
 let as=w.slice(1).map((x,i)=>(x-w[i])/2),a=[];
 while(as.length){a.push(as.at(-1));as=as.slice(1).map((x,i)=>Math.abs(x-as[i]));}
 let h=(q-p)/2,b=[h];
 for(const x of a)b.push(h=Math.abs(h-x));
 return {q,a,b,fc:a.findIndex((x,i)=>x>=2&&b[i+1]<=1)+1};
}
const hist=a=>Array.from(a).sort((x,y)=>x-y).join();
for(const [p,q,k,sa,sb,fa,fb,d,ma,mb,sameHist] of [
 [392059,3376369,15,392069,3376379,3,4,1,7,5,false],
 [421303,1415497,12,421313,1415507,6,5,2,12,7,true]
]){
 const x=make(p,k),y=make(q,k);
 if(x.q!==sa||y.q!==sb||x.fc!==fa||y.fc!==fb||x.b[0]!==5||y.b[0]!==5||
    x.a[0]!==y.a[0]||x.a[1]!==y.a[1]||x.a.at(-1)!==y.a.at(-1)||
    x.a.some((v,i)=>(v-y.a[i])%4!==0||(v>=2)!==(y.a[i]>=2))||
    x.a.filter((v,i)=>v!==y.a[i]).length!==d||Math.max(...x.a)!==ma||Math.max(...y.a)!==ma||
    Math.max(...x.b)!==mb||Math.max(...y.b)!==mb||(hist(x.a)===hist(y.a))!==sameHist)throw Error("witness");
}
```

These windows are short and unanchored. The synthetic [linear named-read obstruction](https://github.com/eliottcassidy2000/math/blob/eaeb45cf4ba2542aae7003beae65f2c21fe2c035/research/gilbreath-first-cooling-sharp-residue-cap-and-probe-budget.md) allows independent packets by choosing the input tape. A real pair with one or two discrepant coordinates does not prove a supply of independent packets, any Cramér bound, or Gilbreath's conjecture.
