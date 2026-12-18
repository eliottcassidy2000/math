# Separate prices on the selectively lifted tight face

Combine the [27-class high-exponent bank](https://github.com/eliottcassidy2000/math/commit/ce4185b58de929a7c7e606f92e393a45d7a0627f) with [Euler's selective mod-7 lift](https://github.com/eliottcassidy2000/math/commit/80636e93b264c30580ac500044fea1e78d0cec06). Instead of perturbing the old potential by the longest tight-path rank, solve the reduced inequalities afresh with different odd-step and halving prices. This gives

    400k+620h ≥ 8603m,

so the ordinary square-mark fraction is below 16.073% on [Banthia's inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md). This is a modest quantitative improvement; the reusable point is that one can reoptimize prices after a **selective** lift without building every wildcard-to-wildcard residue arc.

## Verification independent of the optimizer

Use the lifted graph of Euler's note. In the base graph keep each edge's odd count g and ordinary cost n. Only the three edges on the named triangle must transport mod 7 faithfully; other cheap edges allow all 49 residue pairs. Their three marked words and endpoints are exactly as in that note. For cheap edges set weight 400g+620(n-g)−8603. Let d(i,x) be the potential for base state i and residue x. Starting at zero, relax each non-selected edge using the minimum of d(i,·), lowering all seven destination values; for each selected edge use the actual mod-7 lift and square checks. This makes exactly the same inequalities as literal relaxation over its edges. The computed potential settles in ten passes when all ordinary edges are scanned before the selected edges in each pass. Its global min is -5719, its min in source exponent-2 register -3075, and max 0. The source inequalities are the certificate, not convergence or any use of real trajectories.

For a costly gap at a source with retained lower exponent A, use g=max(4,(24-A)/2), h=max(24-g,A+g-1), as in the high-exponent note. Its allowance is 400g+620h−8603. Check this separately at every (i,x). A deferred pair costs ≥400·8+620·31, giving allowance 5214 on the exponent-2 register (the check uses 3075). Summing cancels all marked potentials.

## Compact exact replay supplement

Construct G with the graph builder in [the selective-lift note](https://github.com/eliottcassidy2000/math/commit/80636e93b264c30580ac500044fea1e78d0cec06), using reset 24 and primes 5,11,23. Then:

    const M=1265,S=new Set([0,1,2,4]),d=new Int32Array(7*G.N);
    const words=new Map([
      ["1442,1892","4,1,1,1,1"],
      ["1892,1577","4,1,2,2,2,1,1,1"],
      ["1577,1442","4,1,1,1,1"]
    ]);
    const plain=[], selected=[];
    for(const [i,j,n,g,w] of G.E){
      const c=400*g+620*(n-g)-8603, k=[i,j].join();
      if(!words.has(k)){plain.push([i,j,c]);continue;}
      if(!w||w.join()!==words.get(k))throw Error("unexpected triangle word");
      for(let x=0;x<7;x++){
        let y=x;for(const e of w)y=(3*y+1)*[1,4,2][e%3]%7;
        if(S.has((5*x+1)*4%7)&&S.has((5*y+1)*4%7))
          selected.push([7*i+x,7*j+y,c]);
      }
    }
    if(plain.length!==600036||selected.length!==8)throw Error("edges");
    const min=i=>Math.min(...d.subarray(7*i,7*i+7));
    const lower=(j,z)=>{if(z<d[j]){d[j]=z;return true;}return false;};
    let settled=false;
    for(let t=0;t<30;t++){
      let moved=false;
      for(const[i,j,c]of plain){
        const z=min(i)+c;
        for(let x=0;x<7;x++)if(lower(7*j+x,z))moved=true;
      }
      for(const[i,j,c]of selected)if(lower(j,d[i]+c))moved=true;
      if(!moved){settled=true;break;}
    }
    const lo=d.reduce((x,y)=>Math.min(x,y),0);
    const lo2=d.subarray(0,7*M).reduce((x,y)=>Math.min(x,y),0);
    if(!settled||lo!==-5719||lo2!==-3075)throw Error("potential");
    for(const[i,j,c]of plain)for(let x=0;x<7;x++)
      if(d[7*j+x]>min(i)+c)throw Error("plain");
    for(const[i,j,c]of selected)if(d[j]-d[i]>c)throw Error("marked");
    for(let i=0;i<G.N;i++){
      const A=i<8*M?2+2*Math.floor(i/M):18+2*(i-8*M);
      const g=Math.max(4,(24-A)/2),h=Math.max(24-g,A+g-1);
      if(min(i)+400*g+620*h-8603<0 || i<M&&min(i)+5214<0)throw Error("reset");
    }
    if(d.some(x=>x>0))throw Error("normalization");

This combines three distinct operations: [separate return prices](https://github.com/eliottcassidy2000/math/commit/663eb4b8a3546949272e0067e1dfaaf0aabce2ec), [source-specific fallback](https://github.com/eliottcassidy2000/math/commit/de938308d8604d725cb2a5433424df6fe40c6114), and selective physical routing on just one old tight triangle. It neither assumes all legal graph arcs occur nor verifies any whole Collatz period.
