# No three-swap repair of the physical 2240 near-bank

The [4256-read near-bank](https://github.com/eliottcassidy2000/abstract-structures/blob/f8546cde18d077f0e87b17624f3667fe989fe733/concepts/marked-path-jet-comparison/gilbreath-row155-2240-near-optimal-physical-bank.md) cannot become an exact uniform 2240 bank by replacing at most three reads with unused balanced reads. No orbit-preservation assumption enters.

Mark the 24 pair tests whose discrepancy is nonzero: 12 require +2 and 12 require −2. An addition has an error bit if it fails to separate on a +2 test or separates on a −2 test. For removals reverse this convention. With k replacements, the desired signed change at each marked test is 2, and its maximal signed change is k, so the required number of error bits at each marked test is k−2.

One swap is impossible by magnitude. Two swaps require zero error bits throughout; none of the 1748 additions or 4256 removals even individually has zero error bits. For three swaps the six error masks must partition all 24 bits. Independently, all target distance changes are even, so the XOR of the three new reads equals the XOR of the three old reads: the observed differences span the entire 15-dimensional coordinate space. This is a second, independent matching key, not just a check on the 24 marked tests.

Exact census: 817 addition triples and 3622 removal triples have pairwise disjoint error masks internally. No two join on both complementary union and equal XOR. Here is a replay (pass the literal hex field from the source note; line breaks allowed):
```js
function replay(hex) {
  const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
  const p=x=>{x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};
  const M=hex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16));
  const used=new Set(M);
  const A=Array.from({length:32768},(_,x)=>x)
    .filter(x=>!used.has(x)&&W.reduce((s,w)=>s+p(w&x),0)===10);
  const hot=W.flatMap((a,i)=>W.slice(0,i).map(b=>a^b))
    .map(d=>[d,2240-M.reduce((s,m)=>s+p(m&d),0)]).filter(x=>x[1]);
  const full=(1<<hot.length)-1;
  function scan(U,s,visit) {
    const q=U.map(m=>hot.reduce((v,[d,e],j)=>v|((p(m&d)^(s*e>0?1:0))<<j),0));
    let count=0;
    for(let i=0;i<U.length;i++)for(let j=0;j<i;j++)if(!(q[i]&q[j]))
      for(let k=0;k<j;k++)if(!((q[i]|q[j])&q[k])) {
        count++;
        visit(q[i]|q[j]|q[k],U[i]^U[j]^U[k]);
      }
    return [q.filter(x=>!x).length,count];
  }
  const keys=new Set(); let matches=0;
  const a=scan(A,1,(q,x)=>keys.add(q*32768+x));
  const r=scan(M,-1,(q,x)=>{if(keys.has((full^q)*32768+x))matches++});
  return {hot:hot.length,a,r,matches};
}
// {hot:24,a:[0,817],r:[0,3622],matches:0}
```

This is a lower bound on the change from one explicit physical bank, not a nonexistence result at distance 2240. The next case is exactly a two-fold cover of the marked tests coupled to the 15-bit XOR key.