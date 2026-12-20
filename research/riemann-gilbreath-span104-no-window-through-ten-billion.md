# No span-104 two-fold guarded window through 10 billion

The [wheel floor](https://github.com/eliottcassidy2000/math/blob/697d4d1882f5a79cbd79ddfc5722095f10440f14/research/riemann-gilbreath-two-guarded-switches-wheel-floor.md) gives the unique locally admissible four-mask template at span 104. The ten anchors have offsets H=(0,8,20,36,48,56,68,84,96,104); exactly one of 26/30 and exactly one of 74/78 must be prime, and every other site composite.

Through 10^10 (including the last site), the wheel modulo 223092870 leaves 1,384,546 starts above 997, across 30,888 residue classes. Presieving all ten anchors through prime 997 leaves 782 starts. Exactly two starts have all anchors prime. At 5511397673 the additional prime offsets are (6,26,38); at 6713500883 they are (18,50,60,66,78). Neither is a guarded switch window. No small start up to 997 has all anchors prime.

Exact replay (base-two Fermat is used only as a composite filter; all survivors are certified by trial division):

    const N=1e10,H=[0,8,20,36,48,56,68,84,96,104];
    let mod=1,res=[0];
    for(const p of [2,3,5,7,11,13,17,19,23]){
      const rr=[];
      for(const r of res)for(let i=0;i<p;i++){
        const x=r+i*mod;if(H.every(a=>(a+x)%p))rr.push(x);
      }
      res=rr;mod*=p;
    }
    const c=new Uint8Array(100001), ps=[];
    for(let i=2;i<c.length;i++)if(!c[i]){
      ps.push(i);for(let j=i*i;j<c.length;j+=i)c[j]=1;
    }
    const filters=ps.filter(p=>p>23&&p<=997).map(p=>{
      const b=new Uint8Array(p);for(const a of H)b[(p-a%p)%p]=1;return [p,b];
    });
    function fermat(x){
      let d=BigInt(x-1),p=BigInt(x),a=2n,v=1n;
      while(d){if(d&1n)v=v*a%p;a=a*a%p;d>>=1n;}return v===1n;
    }
    const prime=x=>{
      if(x<2)return false;for(const p of ps){if(p*p>x)return true;if(x%p===0)return false;}return true;
    };
    let count=0,sub=0,sur=[];
    for(const r of res)outer:for(let x=r;x+104<=N;x+=mod){
      if(x<=997)continue;count++;
      for(const [p,b] of filters)if(b[x%p])continue outer;
      sub++;
      if(H.every(a=>fermat(x+a))&&H.every(a=>prime(x+a)))sur.push(x);
    }
    for(let x=2;x<=997;x++)if(H.every(a=>prime(x+a)))sur.push(x);
    console.log(res.length,count,sub);
    for(const x of sur)
      console.log(x,Array.from({length:105},(_,i)=>i).filter(i=>!H.includes(i)&&prime(x+i)));

The exact-span exclusion is stronger in height than the previous all-span scan; it does not extend that all-span result and leaves larger spans open.
