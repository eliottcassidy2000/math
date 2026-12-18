# One fixed residue read suffices for every checked leading Gilbreath diagonal

Let p be an actual prime endpoint, freeze the earlier labels and their right diagonal, and give the terminal label's residue (row zero). The substitute need not be prime. On all 13,005 leading endpoints from 13 through 139,999:

- **Above the preceding prime:** one named output residue modulo 8 suffices, and one modulo 3 also suffices.
- **All integer substitutes:** one named output residue modulo 5 suffices. Modulo 3, one suffices except at 17, 23, and 47, where exactly two suffice. Valid pairs of row indices are (1,5), (1,7), and (1,5), respectively. Moduli 2 and 4 fail even with all rows at endpoint 13, also on the increasing domain.

Here *suffices* means every substitute matching the named reports reaches the exact true diagonal by depth min(61,i), where i is the available number of output rows. The tested true apex is 1. Zero output reports can never suffice on any of these unbounded input domains. Since the only smaller integer moduli than 5 are 1 through 4, 5 is the smallest uniform one-read modulus for the all-integer finite census. The cutoff 61 is sharp for uniform exact coalescence using observations only through that row, as documented in the [precision-independent fence](https://github.com/eliottcassidy2000/abstract-structures/blob/9927d1a853177cb3afd25226072066eeebd22100/abstract-concepts/gilbreath-precision-independent-leading-diagonal-61-row-fence.md). For modulus 8 with increasing labels the one report at 31,469 can be at row 51, and at 40,693 it must be row 61 among indices up to 61.

## Exact finite cover including the two infinite tails

Let b_1,...,b_d be the fixed drivers, w_j(x) the result after j folds starting at x, and B their sum. For x>B, every fold subtracts, so w_j(x)=x−sum_(k≤j)b_k. Since the first driver is the preceding prime q, for x<2q−B the first fold gives q−x and the subsequent folds subtract, giving w_j(x)=2q−x−sum_(k≤j)b_k for j≥1. Each tail has a constant entire residue transcript on the fixed starting class. Regardless of whether the first representative happens to have the true depth-d value, each tail contains arbitrarily large final outputs, so its disagreement mask is a constraint.

Scan each permitted starting integer in the residue class in between, retaining its mask of disagreeing rows only if w_d(x) differs from w_d(p). A read works exactly when its row lies in every bad mask (including the infinite tails). Two reads work exactly when they hit every mask. The same lower bound applies on a deterministic adaptive observer's true transcript: a missed witness produces exactly that branch and the wrong output. At 17 the two tails already have disjoint masks, proving one read impossible; the exact scan gives the same obstruction at 23 and 47. At 13 the right tail agrees at all rows mod 4, hence also mod 2; for example terminal 25 preserves both but changes the apex to 5. Mod 1 is uninformative.

The previously published [sparse eight-read observer](https://github.com/eliottcassidy2000/abstract-structures/blob/29236baef02758fb05249612cfa47cb5561dfdc3/abstract-concepts/gilbreath-terminal-alias-sparse-mod8-read-bank.md) preserves the entire full observer's feasible set *at each step*. The single read need only preserve the final deterministic state. There is no claim that it reconstructs intermediate states. The modulus-3 all-integer comparison uses the domain from [Heraclitus's two-sided fold](https://github.com/eliottcassidy2000/math/blob/47738db87a64f33191a3d44e4067a16821bdb0c3/research/heraclitus-gilbreath-two-sided-terminal-alias-first-fold-reflection.md).

## Archive moves

- The [bounded last-gap intervals](https://github.com/eliottcassidy2000/math/commit/57cdd40581a820e4640c7ac2c1f39e640397af77) suggested replacing exhaustive domain search by a finite address interval. Here the affine tails compactify the unbounded domain exactly.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/math/commit/d713b1fb99d4d1a55d80926f686684ea7a86455f) asks what the entire read bank rules out rather than paying for each cell touched. Here the nonlinear replacement is a hitting test on the true transcript, not a linear-span argument.
- [First-hit dilation](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1) separates contact depth from the eventual output. It led to recording both the earliest permissible read and the depth at which equality is certified.

## Replay

```js
const P=[], S=new Uint8Array(140000).fill(1);
for(let p=2;p*p<S.length;p++)if(S[p])for(let j=p*p;j<S.length;j+=p)S[j]=0;
for(let p=2;p<S.length;p++)if(S[p])P.push(p);
const modes=[[8,0],[3,0],[3,1],[5,1]];
const res=modes.map(()=>({one:0,two:[],latest:[0,0],n:0}));
let D=[2];
for(let i=1;i<P.length;i++){
  const p=P[i],q=P[i-1],d=Math.min(i,61),N=[p];
  for(const b of D)N.push(Math.abs(N[N.length-1]-b));
  if(p>=13){
    if(N[i]!==1)throw Error("true apex");
    const B=D.slice(0,d).reduce((a,b)=>a+b,0);
    for(let j=0;j<modes.length;j++){
      const [M,all]=modes[j], out=res[j];
      const L=p-M*Math.floor((p-q-1)/M);
      const hi=L+M*Math.max(0,Math.floor((B-L)/M)+1);
      const lo=all?p-M*(Math.floor((B+p-2*q)/M)+1):L;
      const bad=new Set;
      let ok=(1n<<BigInt(d))-1n;
      for(let x=lo;x<=hi;x+=M){
        out.n++;
        let w=x, mask=0n;
        for(let k=0;k<d;k++){
          w=Math.abs(w-D[k]);
          if((w-N[k+1])%M)mask|=1n<<BigInt(k);
        }
        if(w!==N[d]||x===hi||(all&&x===lo)){ok&=mask;bad.add(mask);}
      }
      if(ok){
        out.one++;
        const first=(ok&-ok).toString(2).length;
        if(first>out.latest[0])out.latest=[first,p];
      }else{
        let pair;
        for(let a=0;a<d&&!pair;a++)for(let b=a+1;b<d;b++){
          const v=(1n<<BigInt(a))|(1n<<BigInt(b));
          if([...bad].every(x=>x&v)){pair=[a+1,b+1];break;}
        }
        if(!pair)throw Error("no two-read bank");
        out.two.push([p,pair]);
      }
    }
  }
  D=N;
}
if(JSON.stringify(res.map(x=>x.one))!=="[13005,13005,13002,13005]"||
   JSON.stringify(res[2].two)!=="[[17,[1,5]],[23,[1,7]],[47,[1,5]]]"||
   res.some(x=>String(x.latest)!=="61,40693"))throw Error(JSON.stringify(res));
console.log(res);
```

The finite replay neither proves an infinite supply of such one-read certificates nor resolves Gilbreath. In particular, it cannot be transferred to windows where earlier labels also change.
