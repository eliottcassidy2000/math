# On balanced prime lanes, one adaptive trusted pool replaces three fixed pools

The [balanced-panel sieve](https://github.com/eliottcassidy2000/math/blob/c25c1ec738db25554b2d6182246e2257476f1469/research/erdos-gilbreath-balanced-two-panel-rank-residue-saturation.md) exhibits all 128 even eight-lane masks at every marked rank/residue class. Its three trusted XORs after eight once-read raw bits are optimal **if the pools are fixed**. If the trusted pool can depend on the raw transcript, just **one** is necessary and sufficient. This is complementary to [the raw-only noisy lane bound](https://github.com/eliottcassidy2000/abstract-structures/blob/a25058f3dd87dc7b93adab9fc7798762eb52149b/abstract-concepts/gilbreath-noisy-rank-marked-lane-zero-test.md), which allows rereading noisy sites but no trusted pools.

## The adaptive budget

Let x be any even-weight n-bit vector, n≥2. Decide x=0 versus x≠0. At most s distinct raw coordinates can be read, at most one raw answer can be wrong, and there are no raw rereads. A trusted report is a chosen linear XOR of the true x. The exact worst-case trusted-report budget is n−1 when s=0, and max(1,n−s) when 1≤s≤n. When n≥3 the strategy never needs a trusted singleton: in an even vector that singleton equals the XOR of its complement.

Upper bound. If s<n, leave one of the unread sites as a parity anchor; use n−s−1 trusted reports to check all other unread sites and reject if any is 1. When all were zero, the anchor is the parity of the s actual raw bits. Now make the s raw reads and let their observed word be y. If y has weight at least two, reject immediately. If y is a singleton at i, one trusted report of x_i decides: if x_i=0, the sole possible lie was spent producing that 1, so all other read bits are zero, and parity fixes the anchor to zero. If y=0, the actual vector on read sites has weight at most one; its parity is therefore an exact test, using at most one report. If all n raw sites are read, the y=0 case is already decided by the even promise.

Lower bound. Follow a truthful all-zero transcript. Let s' distinct raw bits be queried there and let K be the common kernel of its trusted report forms on the even subspace. If s'=0, dim K=0 is necessary. Otherwise projection of K to those s' raw bits must be injective and have no unit vector: any other candidate with zero or one raw mismatch and the same trusted answers follows the identical transcript. Such a subspace has dimension at most s'−1. Since dim K≥n−1−r for r trusted reports on the path, r≥n−s'. In addition r=0 never works even with n raw bits: the observed singleton e_i fits both x=0 and x=e_i+e_j, j≠i, with one lie (the entire raw transcript can be simulated this way if some queries are skipped). Thus r is at least max(1,n−s).

For n=8 the adaptive row for s=8,7,…,0 is **1,1,2,3,4,5,6,7,7**, compared with the fixed row **3,3,4,5,6,6,7,7,7**. In particular seven raw reads plus one adaptive trusted pool suffice on every marked actual-prime fiber in the sieve. No claim is made that a true-parity oracle comes free, or that every mask recurs arbitrarily late.

## Two lies: the exact trusted budget, even with interleaving

For at most two wrong raw answers, the exact trusted-report budget is
```
s=0:       n−1
1≤s<n:     n−s−1 + ceil(log₂(s+1))
s=n:       ceil(log₂ n).
```
To lower-bound it, follow the all-zero transcript, with s' raw sites actually read. No nonzero even vector with at most two ones at those sites may have all-zero trusted reports. When some sites are omitted, choose one omitted anchor and subtract its report column from every other column. The m'−1 other omitted differences must be independent; modulo their span, the s' read differences must be nonzero and pairwise distinct. Otherwise an even nonzero rival with at most two read ones has the identical transcript. With no omissions the columns just need to be pairwise distinct. These bounds decrease weakly as s' increases, so they also apply when only s'≤s reads are made. This is the same linear-algebra test as for fixed pools and one lie, but here it bounds arbitrary adaptive pools and two lies along a specified transcript.

For the upper bound, use m−1 trusted zero checks to remove all but one omitted site if s<n. If the observed raw word has weight zero, use distinct nonzero columns on the s read coordinates (distinct columns, with zero allowed, if s=n). If it has weight one, check the suspect bit. If that bit is zero, the remaining actual read word has weight at most one; one parity check settles it when s<n, and the even promise already settles it when s=n. If the observed word has weight two, check those two sites: if both are zero then both errors were spent. Higher weight rejects. The extra budget of two covers the weight-one/two cases as soon as s≥2 with an omission, or n≥3 with no omission; for the smaller cases a single trusted bit after the initial checks determines the remaining scalar. As before, use complements to avoid singleton pools when n≥3.

For n=8 the two-lie trusted row for s=8,7,…,0 is **3,3,4,5,6,6,7,7,7**. Thus adapting the pools saves exactly two reports at the seven- and eight-raw-read operating points for one lie, but not for two lies compared with the old one-lie fixed row.

```js
const checkTwo = function(){let cases=0;const pc=x=>x.toString(2).replace(/0/g,"").length;
 for(let n=2;n<=9;n++)for(let s=0;s<=n;s++){
 const all=(1<<n)-1,raw=(1<<s)-1;
 const cap=!s?n-1:s===n?Math.ceil(Math.log2(n)):n-s-1+Math.ceil(Math.log2(s+1));
 for(let x=0;x<=all;x++)if(!(pc(x)&1))for(let err=0;err<=raw;err++)if(pc(err)<=2){
  let r=0;const ask=y=>{r++;return pc(x&y)&1;};let positive=false;
  for(let j=s;j<n-1;j++)positive=Boolean(ask(all^(1<<j)))||positive;
  if(!positive&&s){
   const y=(x&raw)^err,w=pc(y);
   if(w>2)positive=true;
   else if(w===2){for(let j=0;j<s;j++)if(y>>j&1)positive=Boolean(ask(all^(1<<j)))||positive;}
   else if(w===1){positive=Boolean(ask(all^y));if(!positive&&s<n&&s>1)positive=Boolean(ask(raw^y));}
   else for(let j=0,labels=s+(s<n);(1<<j)<labels;j++){
    let m=0;for(let i=0;i<s;i++)if(((i+(s<n))>>j)&1)m|=1<<i;
    positive=Boolean(ask(m))||positive;
   }
  }
  if(n===2&&s===n){ // two equal true bits; one trusted read always suffices.
   positive=Boolean(x&1);r=1;
  }
  if(positive!==(x!==0)||r>cap)throw Error([n,s,x,err,r,cap]);
  cases++;
 }
 }
 return cases;};
console.log(checkTwo()); // 70142 cases
```

## Exact replay of the one-lie algorithm

```js
const check = function(){
 let trials=0;
 const pc=x=>x.toString(2).replace(/0/g,"").length;
 for(let n=2;n<=9;n++)for(let s=0;s<=n;s++){
  const raw=(1<<s)-1,full=(1<<n)-1;
  for(let x=0;x<=full;x++)if(!(pc(x)&1)){
   for(let err=-1;err<s;err++){
    let t=0;
    const ask=m=>{t++;return pc(m&x)&1;};
    let out=false;
    if(!s){for(let j=0;j<n-1;j++)out=Boolean(ask(full^(1<<j)))||out;}
    else {
     for(let j=s;j<n-1;j++)out=Boolean(ask(full^(1<<j)))||out;
     if(!out){
      const y=(x&raw)^(err<0?0:1<<err);
      if(pc(y)>=2)out=true;
      else if(y)out=Boolean(ask(full^y));
      else if(s<n)out=Boolean(ask(raw===1?full^raw:raw));
     }
    }
    const cap=s===0?n-1:Math.max(1,n-s);
    if(out!==(x!==0)||t>cap)throw Error([n,s,x,err,t]);
    trials++;
   }
  }
 }
 return trials;
};
console.log(check()); // 23548 mask/error/start-budget cases
```
