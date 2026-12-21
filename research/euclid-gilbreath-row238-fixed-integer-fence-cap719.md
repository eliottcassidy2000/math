# Fixed row-238 integer fence at cap 719

The [727 fixed-phase witness](https://github.com/eliottcassidy2000/abstract-structures/blob/864bc764930f4f77da5da4fbe2d780cd26714d2e/abstract-concepts/gilbreath-row238-integral-fence-switches-683-and-727.md) extends down one prime rung. Keeping **every** original bank phase fixed leaves 490 even holes. The following **116** new classes cover all 490, with largest paid prime **719**. Each listed class has a private hole.

Use Q, base, x and prime from the [pinned cap-691 note](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md). The sign convention (p,r) kills offsets r mod p.

```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,70],[131,31],[137,90],[139,124],[149,52],[151,65],[157,49],[163,21],[167,90],[173,18],[179,90],[181,175],[191,68],[193,30],[197,183],[199,144],[211,173],[223,153],[227,217],[229,183],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,241],[281,136],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,240],[349,313],[353,7],[359,10],[367,11],[373,45],[379,50],[383,160],[389,350],[397,171],[401,165],[409,84],[419,160],[421,228],[431,406],[433,330],[439,47],[443,273],[449,324],[457,9],[461,229],[463,309],[467,156],[479,22],[487,25],[491,169],[499,59],[503,130],[509,212],[521,60],[523,372],[541,369],[547,264],[557,137],[563,483],[569,564],[571,366],[577,46],[587,319],[593,220],[599,263],[601,312],[607,598],[613,87],[617,41],[619,430],[631,624],[641,506],[643,86],[647,561],[653,192],[659,437],[661,102],[673,301],[677,361],[683,204],[691,386],[701,237],[709,20],[719,287]]
old=[(p,(-x)%p) for p in base]
U=[d for d in range(0,4483,2) if d not in Q and all((x+d)%p for p in base)]
assert len(U)==490 and len(Q)==240
assert len(F)==116 and max(p for p,r in F)==719
assert all(p not in base for p,r in F)
rows=old+F
assert len({p for p,r in rows})==len(rows)
assert all(prime(p) and 0<=r<p and all(q%p!=r for q in Q) for p,r in rows)
count={d:sum(d%p==r for p,r in F) for d in U}
assert min(count.values())>=1
assert all(any(d%p==r and count[d]==1 for d in U) for p,r in F)
z,M=0,1
for p,r in rows:
    z+=M*((-r-z)*pow(M,-1,p)%p); M*=p
z+=M
assert len(str(M))==326 and z>max(p for p,r in rows)
assert all((z+r)%p==0 for p,r in rows)
assert all((z+q)%p for p,r in rows for q in Q)
assert all(any((z+d)%p==0 for p,r in rows) for d in range(4483) if d not in Q)
```

The [latest fixed lower bound of 643](https://github.com/eliottcassidy2000/math/blob/6ddac987f1e0e3857c10f5d8cd06654da4594f8a/research/littlewood-gilbreath-row238-fixed-cap641-exclusion.md) gives a **643–719** bracket as of this certificate. The [fixed 643 inherited-weight screen](https://github.com/eliottcassidy2000/math/blob/6a9f8c5c2e71aaef3dd082f3314f7a538dfcb7e5/research/weil-gilbreath-row238-fixed643-inherited-weight-screen.md) does not itself exclude 643. This is a composite fence, not simultaneous prime realization or proof of Gilbreath.

## Improved fixed witness at cap 709

The same verifier with the following substituted F, len(F)=115, maximum=709 and len(str(M))=323 gives a second reduction, keeping all original phases fixed. All 115 rows again have private holes. The fixed bracket is now **643–709**.

```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,117],[131,31],[137,90],[139,116],[149,52],[151,65],[157,49],[163,21],[167,90],[173,18],[179,90],[181,175],[191,68],[193,30],[197,183],[199,144],[211,173],[223,153],[227,217],[229,183],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,136],[283,92],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,240],[349,43],[353,7],[359,10],[367,11],[373,45],[379,50],[383,160],[389,146],[397,89],[401,302],[409,84],[419,160],[421,374],[431,406],[433,257],[439,397],[443,314],[449,324],[457,9],[461,90],[463,309],[467,193],[479,231],[487,25],[491,70],[499,74],[503,130],[509,212],[521,60],[523,511],[541,365],[547,51],[557,430],[563,236],[569,564],[571,366],[577,568],[587,363],[593,174],[599,373],[601,312],[607,421],[613,87],[617,558],[619,55],[631,279],[641,529],[643,391],[647,561],[653,192],[659,484],[661,102],[673,22],[677,361],[683,204],[691,545],[701,161],[709,156]]
```