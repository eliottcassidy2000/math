\\ Run with gp -fq tower_ranks.gp. Independent generators are in low-bit order.
check_tower() = {
  my(gens = [7,65,30,22], ranks = vector(16), ds = vector(16));
  my(expected = [0,1,2,1,1,2,1,2,1,2,1,2,1,2,1,2]);
  my(sums = [4,10,22], proper_max = [3,6,14]);
  for(mask = 0, 15,
    my(d = core(prod(j=1, 4, if(bittest(mask, j-1), gens[j], 1))));
    my(E = ellinit([-d^2,0]), rk = ellrank(E));
    if(rk[1] != expected[mask+1] || rk[2] != expected[mask+1],
      error("rank bounds for ", d, " differ: ", rk));
    for(j=1, #rk[4], if(!ellisoncurve(E,rk[4][j]),error("invalid point")));
    ds[mask+1] = d;
    ranks[mask+1] = rk[1];
    print("d=",d," algebraic rank ",rk[1],"..",rk[2]);
  );
  if(#Set(ds) != 16, error("dependent generating classes"));
  for(m=2, 4,
    my(n=2^m, total=sum(i=1,n,ranks[i]), freq=vector(total+1), hi=0);
    if(total != sums[m-1] || vecmax(ranks[1..n]) != 2, error("field ranks"));
    for(a=1, n-1,
      my(inside=sum(x=0,n-1,if(hammingweight(bitand(x,a))%2==0,ranks[x+1],0)));
      my(larger=max(inside,total-inside));
      hi=max(hi,larger);
      freq[larger+1]++;
    );
    if(hi != proper_max[m-1],error("improper subfield maximum"));
    print("degree ",n," total rank ",total,"; maximal subfields by larger relative twist rank");
    for(i=1,#freq,if(freq[i],print("  ",i-1,": ",freq[i])));
  );
}
iferr(check_tower(), err, print(err); quit(1));
quit(0);
