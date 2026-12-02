\\ Standalone verifier for the degree-16 totally real base in RESULT.md.
\\ Usage: /opt/homebrew/bin/gp -fq verify.gp

require(test, message) = if(!test, error(message));

\\ All conjugates are real here. The coefficients of +/-h(-X) being
\\ positive exclude a zero or negative root of the characteristic polynomial h.
totally_positive(f, element) = {
  my(h = charpoly(Mod(element, f), 't), n = poldegree(h));
  return(vecmin(Vec((-1)^n * subst(h, 't, -'t))) > 0);
}

verify() = {
  my(f = y^4 - 9*y^2 + 19);
  my(eta = -534*y^3 - 684*y^2 + 2868*y + 5643);
  my(b = [y^2-2, 2*y^3-y^2-10*y+10, 3, 10*y^3-16*y^2-56*y+95,
          3*y^2-8, y^2-4*y+5, y^2-1, 2*y^3-3*y^2-10*y+22]);
  my(samples = [[29,17],[61,12],[61,29],[109,61],
                [139,91],[149,34],[149,115],[151,66]]);
  my(rows = matrix(8,8), masks = vector(8));
  my(nf, eq, g, K, a, prime11, norms = vector(8), radicand, delta, expected);
  my(discK, N, basePolynomial, previousDisc);

  require(polisirreducible(f) && polsturm(f)==4, "quartic field");
  require(totally_positive(f,eta), "sign of eta");
  for(j=1,8,require(totally_positive(f,b[j]),"sign of Kummer generator"));

  for(i=1,8,
    my(p=samples[i][1], s=samples[i][2], val);
    require(isprime(p) && subst(f,y,s)%p==0 && subst(deriv(f,y),y,s)%p!=0,
            "Hensel witness for quartic");
    require(kronecker(subst(eta,y,s),p)==1, "Hensel witness for octic");
    for(j=1,8,
      val=kronecker(subst(b[j],y,s),p);
      require(abs(val)==1, "nonunit at a test place");
      rows[i,j]=(1-val)/2;
      masks[i]+=2^(j-1)*rows[i,j]));
  require(matrank(Mod(1,2)*rows)==8, "independence over K");
  print("Legendre row masks = ", masks, ", rank mod 2 = 8");

  nf=nfinit(f);
  eq=rnfequation(nf,x^2-eta,1);
  g=subst(eq[1],x,z);
  require(poldegree(g)==8 && polisirreducible(g) && polsturm(g)==8,"octic field");
  K=nfinit(g);
  a=Mod(subst(lift(eq[2]),x,z),g);
  require(subst(f,y,a)==0 && (Mod(z,g)-eq[3]*a)^2==subst(eta,y,a),
          "embedding into octic field");
  discK=K.disc;
  require(discK==2^12*3^4*5^6*11*19^5*41^2*89,"octic discriminant");
  print("degree(K) = 8, real places = 8, disc(K) = ",discK);

  require(subst(f,y,-1)%11==0 && subst(deriv(f,y),y,-1)%11!=0 &&
          kronecker(subst(eta,y,-1),11)==-1, "inert auxiliary place");
  prime11=idealadd(K,11,a+1);
  require(idealnorm(K,prime11)==121 && idealismaximal(K,prime11), "auxiliary prime");
  for(j=1,8,
    radicand=subst(b[j],y,a);
    delta=idealhnf(K,rnfdisc(K,x^2-radicand)[1]);
    expected=if(j==7,prime11,idealhnf(K,1));
    require(delta==expected,Str("relative discriminant ",j));
    norms[j]=idealnorm(K,delta));
  print("relative discriminant norms over K = ",norms);
  print("the seventh relative discriminant equals (11, y+1) O_K");

  N=11*discK;
  basePolynomial=rnfequation(K,x^2-(a^2-1));
  require(poldegree(basePolynomial)==16 && polisirreducible(basePolynomial) &&
          polsturm(basePolynomial)==16 && nfdisc(basePolynomial)==N^2,
          "absolute degree, signature and discriminant of B");
  print("degree(B) = 16, real places = 16, disc(B) = ",N^2);
  require(1-8/4+16/4^2==0,"Golod-Shafarevich equality");
  previousDisc=7^10*13^7*29^4*41^4*97*113^2;
  require(N^3 < 13*previousDisc^2,"comparison with exact HMR construction");
  require((833243646812031/10^12)^8<N && N<(833243646812032/10^12)^8,
          "rational enclosure");
  print("rd(B)^8 = ",N);
  print("833.243646812031 < rd(B) < 833.243646812032");
  print("exact comparison with the HMR bound = true");
  print("PASS");
}
iferr(verify(), E, print("FAIL: ",E); quit(1));
quit(0);
