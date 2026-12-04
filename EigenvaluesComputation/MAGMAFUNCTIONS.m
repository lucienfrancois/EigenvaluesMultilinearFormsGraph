/*
    ===/ Version 01 December 2026 /===
    Author: Lucien François, University College Dublin

    Start your file with 
        load "MAGMAFUNCTIONS.m";
    to use the functions defined in this file.

    Notes: 
       Use the functions MAGMAFUNCTIONS_help() and MAGMAFUNCTIONS_list() to get a list of
       all functions and their descriptions.

*/

MAGMAFUNCTIONS_registery := [[], [], [], []];
// MAGMAFUNCTIONS_registery[1] : list of functions
// MAGMAFUNCTIONS_registery[2] : list of descriptions
// MAGMAFUNCTIONS_registery[3] : list of types (ARITH, CMBTRCS, BIJCTNS)
// MAGMAFUNCTIONS_registery[4] : list of parameters description
function MAGMAFUNCTIONS_add(registery, LISTOFSTUFF)
    THESTUFF := LISTOFSTUFF;
    if #THESTUFF lt 4 then
        THESTUFF := THESTUFF cat <"No info." : i in [#THESTUFF + 1..4]>;
    end if;
    registery[1] := Append(registery[1], THESTUFF[1]);
    registery[2] := Append(registery[2], THESTUFF[2]);
    registery[3] := Append(registery[3], THESTUFF[3]);
    registery[4] := Append(registery[4], THESTUFF[4]);
    return registery;
end function;

function MAGMAFUNCTIONS_FormatError(functionName, parameters, message)
    errorMessage := functionName cat "(\n";
    for i in [1..#parameters] do
        errorMessage cat:= "    " cat parameters[i][1] cat " : " cat Sprint(parameters[i][2]) cat "\n";
    end for;
    errorMessage cat:= ")\n" cat message;
    return errorMessage;
end function;
// Types : ARITH, CMBTRCS, BIJCTNS, TEST, LINALG, DISP





//===========================================================
//          ARITHMETICS
//===========================================================

function MF_PrimePowersUpTo(m)
    /*
        Returns the list of prime powers p^eta that are less or equal than m.
    */
    if m lt 1 then
        return [];
    end if;
    ListPrimes := PrimesUpTo(m);
    Result := [];
    for p in ListPrimes do
        Result := Result cat [p^eta : eta in [1..Floor(Log(p, m))]];
    end for;
    return Sort(Result);
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_PrimePowersUpTo(m)", "Returns the list of prime powers p^eta that are less or equal than m.", "ARITH", "\tm: positive integer.">
);



//===========================================================
//          COMBINATORICS
//===========================================================

function MF_GBC(q, n, r)
    /*
        Returns the number of r-dimensional subspaces in Fq^n.
    */
    if #Factorization(q) ne 1 then
        error MAGMAFUNCTIONS_FormatError("MF_GBC", < <"q", q>, <"n", n>, <"r", r> >, "q must be a prime power.");
    end if;
    if r lt 0 or n lt 0 then
        error MAGMAFUNCTIONS_FormatError("MF_GBC", < <"q", q>, <"n", n>, <"r", r> >, "n and r must be nonnegative integers.");
    end if;
    if r gt n then
        return 0;
    end if;
    return Floor(&*([1 - q^(n - t) : t in [0..r - 1]] cat [1]) / &*([1 - q^t : t in [1..r]] cat [1]));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_GBC(q,n,r)", "Returns the number of r-dimensional subspaces in Fq^n.", "CMBTRCS", "\tq: prime power,\n\tn,r: non-negative integers.">
);

function MF_NbMatrixRank(n, m, q, r)
    /*
        Counts the number of matrices of rank r of size nxm over Fq.
    */
    if #Factorization(q) ne 1 then
        error MAGMAFUNCTIONS_FormatError("MF_NbMatrixRank", < <"n", n>, <"m", m>, <"q", q>, <"r", r> >, "q must be a prime power.");
    end if;
    if r lt 0 or n lt 0 or m lt 0 then
        error MAGMAFUNCTIONS_FormatError("MF_NbMatrixRank", < <"n", n>, <"m", m>, <"q", q>, <"r", r> >, "n, m, q, and r must be nonnegative integers.");
    end if;
    res := 0;
    for k in [0..r] do
        res := res + (-1)^(r - k) * MF_GBC(q, r, k) * q^(n * k + Binomial(r - k, 2));
    end for;
    return MF_GBC(q, m, r) * res;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_NbMatrixRank(n,m,q,r)", "Counts the number of matrices of rank r of size nxm over Fq.", "CMBTRCS", "\tn,m: non-negative integers,\n\tq: prime power,\n\tr: non-negative integer.">
);

procedure MF_NbMatrixRankTest()
    for test in [1..10] do
        m := Random([1..5]);
        n := Random([1..5]);
        q := Random([2,3,4,5,7]);
        while q^(m*n) gt 10^9 do
            q := Random([2,3,4,5,7]);
            m := Random([1..5]);
            n := Random([1..5]);
        end while;
        r := Random([0..Min(m, n)]);
        printf "Test %o: m = %o, n = %o, q = %o, r = %o, ", test, m, n, q, r;
        count := 0;
        for M in KMatrixSpace(GF(q), m, n) do
            if Rank(M) eq r then
                count +:= 1;
            end if;
        end for;
        if count ne MF_NbMatrixRank(n, m, q, r) then
            error MAGMAFUNCTIONS_FormatError("MF_NbMatrixRankTest", < <"test", test>, <"m", m>, <"n", n>, <"q", q>, <"r", r>, <"count", count>, <"returned", MF_NbMatrixRank(n, m, q, r)> >, "Test failed: counted a different number of matrices of rank r than MF_NbMatrixRank returned.");
        else 
            printf "OK.\n";
        end if;
    end for;
    printf "All tests passed for MF_NbMatrixRank.\n";
end procedure;

function MF_MRDrankdistribution(q,m,n,d,r)    /*
        Given q a prime power, given m,n non-negative integers, given d a positive integer, and given r a non-negative integer,
        returns the number of matrices of rank r in an MRD rank-metric code of minimum distance d in the space of mxn matrices over Fq.
    */

    if #Factorization(q) ne 1 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDrankdistribution", < <"q", q>, <"m", m>, <"n", n>, <"d", d>, <"r", r> >, "q must be a prime power.");
    end if;
    if m lt 0 or n lt 0 or d lt 1 or r lt 0 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDrankdistribution", < <"q", q>, <"m", m>, <"n", n>, <"d", d>, <"r", r> >, "m and n must be nonnegative integers, d must be a positive integer, and r must be a nonnegative integer.");
    end if;

    M := Min(m, n);
    N := Max(m, n);

    if r gt M or (r gt 0 and r lt d) then 
        return 0;
    end if;
    if r eq 0 then
        return 1;
    end if;
    
    res := 0;
    k := N*(M-d+1);
    for j in [0..r-d] do
        res := res + (-1)^j * q^(Binomial(j, 2)) * MF_GBC(q,r,j) *(q^(k - N*(M + j -r)) -1);
    end for;
    return (MF_GBC(q, M, r) * res);
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_MRDrankdistribution(q,m,n,d,r)", "Given q a prime power, given m,n non-negative integers, given d a positive integer, and given r a non-negative integer, returns the number of matrices of rank r in an MRD rank-metric code of minimum distance d in the space of mxn matrices over Fq.", "CMBTRCS", "\tq: prime power,\n\tm,n: non-negative integers,\n\td: positive integer,\n\tr: non-negative integer.">
);


function MF_MRDrankenumerator(q,m,n,d,x,y)
    /*
        Given q a prime power, given m,n non-negative integers, given d a positive integer, and given x,y variables,
        returns the rank enumerator of an MRD rank-metric code of minimum distance d in the space of mxn matrices over Fq.
    */
    if #Factorization(q) ne 1 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDrankenumerator", < <"q", q>, <"m", m>, <"n", n>, <"d", d>, <"x", x>, <"y", y> >, "q must be a prime power.");
    end if;
    if m lt 0 or n lt 0 or d lt 1 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDrankenumerator", < <"q", q>, <"m", m>, <"n", n>, <"d", d>, <"x", x>, <"y", y> >, "m and n must be nonnegative integers, and d must be a positive integer.");
    end if;
    return &+ [MF_MRDrankdistribution(q, m, n, d, r) * x^(Min(m, n) - r) * y^r : r in [0..Min(m, n)]];
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_MRDrankenumerator(q,m,n,d,x,y)", "Given q a prime power, given m,n non-negative integers, given d a positive integer, and given x,y variables, returns the rank enumerator of an MRD rank-metric code of minimum distance d in the space of mxn matrices over Fq.", "CMBTRCS", "\tq: prime power,\n\tm,n: non-negative integers,\n\td: positive integer,\n\tx,y: variables.">
);

function MF_MRDeigenvaluetrilinearforms(q,n1,n2,n3,d,mode)
    /*
        Given q a prime power, given n1,n2,n3 non-negative integers, and given d a positive integer, returns 
        the eigenvalue in the cayley graph of tensors Fq^(n1,n2,n3) generated by rank one tensors, associated to 
        a tensor that generates along the mode-th mode an MRD code of parameters [MxN,...,d], where {M,N,mode} = {n1,n2,n3}.
    */
    if #Factorization(q) ne 1 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDeigenvaluetrilinearforms", < <"q", q>, <"n1", n1>, <"n2", n2>, <"n3", n3>, <"d", d>, <"mode", mode> >, "q must be a prime power.");
    end if;
    if n1 lt 0 or n2 lt 0 or n3 lt 0 or d lt 1 then
        error MAGMAFUNCTIONS_FormatError("MF_MRDeigenvaluetrilinearforms", < <"q", q>, <"n1", n1>, <"n2", n2>, <"n3", n3>, <"d", d>, <"mode", mode> >, "n1, n2, and n3 must be nonnegative integers, and d must be a positive integer.");
    end if;
    if Type(n1) ne RngIntElt or Type(n2) ne RngIntElt or Type(n3) ne RngIntElt or Type(d) ne RngIntElt then
        error MAGMAFUNCTIONS_FormatError("MF_MRDeigenvaluetrilinearforms", < <"q", q>, <"n1", n1>, <"n2", n2>, <"n3", n3>, <"d", d>, <"mode", mode> >, "n1, n2, n3, and d must be integers.");
    end if;

    if mode eq 1 then
        M := Min({n2,n3});
        N := Max({n2,n3});
    elif mode eq 2 then
        M := Min({n1,n3});
        N := Max({n1,n3});
    elif mode eq 3 then
        M := Min({n1,n2});
        N := Max({n1,n2});
    else
        error MAGMAFUNCTIONS_FormatError("MF_MRDeigenvaluetrilinearforms", < <"q", q>, <"n1", n1>, <"n2", n2>, <"n3", n3>, <"d", d>, <"mode", mode> >, "mode must be in {1,2,3}.");
    end if;

    k := N*(M-d+1);
    return (q-1)^(-2) * ( (q^(n1)-1)*(q^(n2)-1)*(q^(n3)-1) - q^(n1+n2+n3) + q^(n1+n2+n3-k)*MF_MRDrankenumerator(q, M, N, d, 1, 1/q ) );
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_MRDeigenvaluetrilinearforms(q,n1,n2,n3,d,mode)", "Given q a prime power, given n1,n2,n3 non-negative integers, and given d a positive integer, returns the eigenvalue in the cayley graph of tensors Fq^(n1,n2,n3) generated by rank one tensors, associated to a tensor that generates along the mode-th mode an MRD code of parameters [MxN,...,d], where {M,N,mode} = {n1,n2,n3}.", "CMBTRCS", "\tq: prime power,\n\tn1,n2,n3: non-negative integers,\n\td: positive integer,\n\tmode: integer in {1,2,3}.">
);

function MF_NbTrankOne(q,N)
    /*
        Counts the number of tensors of trank 1 in (Fq^N1 otimes ... otimes Fq^Nk)
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_NbTrankOne", < <"q", q>, <"N", N> >, "N must be a non-empty sequence of nonnegative integers.");
    end if;
    if exists{j : j in [1..#N] | N[j] lt 0} then
        error MAGMAFUNCTIONS_FormatError("MF_NbTrankOne", < <"q", q>, <"N", N> >, "All entries of N must be nonnegative integers.");
    end if;
    return Floor(&*([q^n - 1 : n in N] cat [1]) / (q-1)^(#N-1));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_NbTrankOne(q,N)", "Counts the number of tensors of trank 1 in (Fq^N1 otimes ... otimes Fq^Nk).", "CMBTRCS", "\tq: prime power,\n\tN = [N1,...,Nk]: non-empty sequence of nonnegative integers.">
);
procedure Test_NbTrankOne()
    q := Random([2,3,4]);
    m := Random([1..5]);
    N := [Random([1..5]) : i in [1..m]];
    NbTrk := MF_NbTrankOne(q,N);
    printf "Testing with q = %o, N = %o, NbTrk = %o : ", q, N, NbTrk;
    if m eq 1 then 
        if NbTrk ne #VectorSpace(GF(q),N[1]) -1 then
            error MAGMAFUNCTIONS_FormatError("Test_NbTrankOne", < <"q", q>, <"N", N>, <"NbTrk", NbTrk> >, "Test failed: the number of rank 1 tensors does not match the number of vectors in GF(q)^N[1].");
        end if;
    elif m eq 2 then
        TrkOne := {TensorProduct(x,y) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]) 
            | not IsZero(x) and not IsZero(y)};
        if NbTrk ne #TrkOne then
            error MAGMAFUNCTIONS_FormatError("Test_NbTrankOne", < <"q", q>, <"N", N>, <"NbTrk", NbTrk> >, "Test failed: the number of rank 1 tensors does not match the number of tensors in the tensor product.");
        end if;
    elif m eq 3 then
        TrkOne := {TensorProduct(x,TensorProduct(y,z)) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]), 
            z in VectorSpace(GF(q),N[3]) 
            | not IsZero(x) and not IsZero(y) and not IsZero(z)};
        if NbTrk ne #TrkOne then
            error MAGMAFUNCTIONS_FormatError("Test_NbTrankOne", < <"q", q>, <"N", N>, <"NbTrk", NbTrk> >, "Test failed: the number of rank 1 tensors does not match the number of tensors in the tensor product.");
        end if;
    elif m eq 4 then
        TrkOne := {TensorProduct(x,TensorProduct(y,TensorProduct(z,w))) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]), 
            z in VectorSpace(GF(q),N[3]), 
            w in VectorSpace(GF(q),N[4]) 
            | not IsZero(x) and not IsZero(y) and not IsZero(z) and not IsZero(w)};
        if NbTrk ne #TrkOne then
            error MAGMAFUNCTIONS_FormatError("Test_NbTrankOne", < <"q", q>, <"N", N>, <"NbTrk", NbTrk> >, "Test failed: the number of rank 1 tensors does not match the number of tensors in the tensor product.");
        end if;
    elif m eq 5 then
        TrkOne := {TensorProduct(x,TensorProduct(y,TensorProduct(z,TensorProduct(w,v)))) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]), 
            z in VectorSpace(GF(q),N[3]), 
            w in VectorSpace(GF(q),N[4]), 
            v in VectorSpace(GF(q),N[5]) 
            | not IsZero(x) and not IsZero(y) and not IsZero(z) and not IsZero(w) and not IsZero(v)};
        if NbTrk ne #TrkOne then
            error MAGMAFUNCTIONS_FormatError("Test_NbTrankOne", < <"q", q>, <"N", N>, <"NbTrk", NbTrk> >, "Test failed: the number of rank 1 tensors does not match the number of tensors in the tensor product.");
        end if;
    end if;
    printf " [OK]\n";
end procedure;



function MF_NbTrankTwo(q,N)
    /*
        Counts the number of tensors of trank 2 in (Fq^N1 otimes ... otimes Fq^Nk)
        KNOWN ONLY FOR t = 1,2,3.
    */
    //KNOWN OTHER CASES
    if q eq 2 and Sort(N) eq [2,2,2,2] then
        return 2268;
    end if;
    if q eq 2 and Sort(N) eq [2,2,2,3] then
        return 13608;
    end if;
    if q eq 2 and Sort(N) eq [2,2,2,4] then
        return 64800;
    end if;
    if q eq 2 and Sort(N) eq [2,2,2,5] then
        return 281232;
    end if;
    //OTHER CASES
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_NbTrankTwo", < <"q", q>, <"N", N> >, "N must be a non-empty sequence of nonnegative integers.");
    end if;
    if #N eq 1 then
        return 0;
    end if;
    if #N eq 2 then
        return MF_NbMatrixRank(N[1], N[2], q, 2);
    end if;
    if #N gt 3 then
        error MAGMAFUNCTIONS_FormatError("MF_NbTrankTwo", < <"q", q>, <"N", N> >, "The formula for counting tensors of trank 2 is only known for k = 1, 2, 3. (or a few specific cases for q = 2 and k = 4)");
    end if;
    //==== Compute q(q-1)(q2-1) (A + BC) ====
    A := (q^N[1]-1)*(q^N[2]-1)*(q^(N[2]-1)-1)*(q^N[3]-1)*(q^(N[3]-1)-1)/((q-1)^3 * (q^2-1)^2);
    B := (q^N[1]-1)*(q^(N[1]-1)-1)*(q^N[2]-1)*(q^N[3]-1)/((q-1)^3 * (q^2-1));
    C := ( (q^(N[2]-1) -1)/(q-1) + (q^(N[3]-1) -1)/(q-1) )/(q+1) 
                    + 0.5*q^2*((q^(N[2]-1)-1)*(q^(N[3]-1)-1))/((q-1)^2);
    return Floor(q*(q-1)*(q^2-1)*(A + B*C));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_NbTrankTwo(q,N)", "Counts the number of tensors of trank 2 in (Fq^N1 otimes ... otimes Fq^Nk) for k=1,2,3.", "CMBTRCS", "\tq: prime power,\n\tN = [N1,...,Nk]: non-empty sequence of nonnegative integers with k=1,2,3.">
);
procedure Test_NbTrankTwo()
    q := Random([2,3,4]);
    m := Random([2..3]);
    N := [Random([2..4]) : i in [1..m]];
    NbTrkOne := MF_NbTrankOne(q,N);
    NbTrkTwo := MF_NbTrankTwo(q,N);
    printf "Testing with q = %o, N = %o, NbTrkOne = %o, NbTrkTwo = %o : ", q, N, NbTrkOne, NbTrkTwo;
    if m eq 2 then 
        TrkOne := {TensorProduct(x,y) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]) 
            | not IsZero(x) and not IsZero(y)};
    elif m eq 3 then 
        TrkOne := {TensorProduct(x,TensorProduct(y,z)) : 
            x in VectorSpace(GF(q),N[1]), 
            y in VectorSpace(GF(q),N[2]), 
            z in VectorSpace(GF(q),N[3]) 
            | not IsZero(x) and not IsZero(y) and not IsZero(z)};
    end if;
    TrkOneSeq := SetToSequence(TrkOne);
    TrkTwo := {TrkOneSeq[i] + TrkOneSeq[j] : i,j in [1..#TrkOneSeq] | i lt j};
    TrkTwo := TrkTwo diff TrkOne;
    TrkTwo := TrkTwo diff {TrkOneSeq[1]*0};
    if NbTrkTwo ne #TrkTwo then
        error MAGMAFUNCTIONS_FormatError("Test_NbTrankTwo", < <"q", q>, <"N", N>, <"NbTrkOne", NbTrkOne>, <"NbTrkTwo", NbTrkTwo>, <"counted", #TrkTwo> >, "Test failed: the number of rank 2 tensors does not match the number of tensors in the tensor product.");
    end if;
    printf " [OK]\n";
end procedure;







//===========================================================
//          BIJECTIONS OF COUNTABLE SETS
//===========================================================

function MF_IntToqary(n, q, size)
    /*
        Converts an integer n in {0..q^size-1} to a sequence in {0,..,q-1} of length size
        such that n = sum_{i=0}^{size-1} a_i * (q^(i)) .
    */
    if n lt 0 or n ge q^size then
        error MAGMAFUNCTIONS_FormatError("MF_IntToqary", < <"n", n>, <"q", q>, <"size", size> >, "n must be in the interval [0..q^size - 1].");
    end if;
    nn := n;
    seq := [0 : i in [1..size]];
    for i in [1..size] do
        seq[i] := nn mod q;
        nn := nn - seq[i];
        nn := Floor(nn / q);
    end for;
    return seq;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntToqary(n,q,size)", "Converts an integer n in {0..q^size-1} to a sequence in {0,..,q-1} of length size such that n = sum_{i=0}^{size-1} a_i * (q^(i)) .", "BIJCTNS", "\tn: integer,\n\tq: integer,\n\tsize: integer.">
);

function MF_qaryToInt(seq, q)
    /*
        Converts a sequence in {0,..,q-1} of length size to an integer 0 <= n < q^(size)
        such that n = sum_{i=0}^{size-1} a_i * (q^(i)) .
    */
    if exists{j : j in [1..#seq] | seq[j] lt 0 or seq[j] ge q} then
        error MAGMAFUNCTIONS_FormatError("MF_qaryToInt", < <"seq", seq>, <"q", q> >, "All entries of seq must be in {0,.., q - 1}.");
    end if;
    size := #seq;
    n := 0;
    for i in [1..size] do
        if seq[i] lt 0 or seq[i] ge q then
            error MAGMAFUNCTIONS_FormatError("MF_qaryToInt", < <"seq", seq>, <"q", q> >, "All entries of seq must be in {0,.., q - 1}.");
        end if;
        n +:= seq[i] * (q^(i - 1));
    end for;
    return n;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_qaryToInt(seq,q)", "Converts a sequence in {0,..,q-1} of length size to an integer 0 <= n < q^(size) such that n = sum_{i=0}^{size-1} a_i * (q^(i)) .", "BIJCTNS", "\tseq: sequence of integers,\n\tq: integer.">
);

procedure MF_BijectionqaryTest(q, size)
    /*
        Tests the bijection between integers and q-ary sequences of given size.
    */
    for n in [0..q^size - 1] do
        printf "n = %o: ", n;
        seq := MF_IntToqary(n, q, size);
        printf "seq = %o; ", seq;
        m := MF_qaryToInt(seq, q);
        printf "m = %o\n", m;
        if n ne m then
            error MAGMAFUNCTIONS_FormatError("MF_BijectionqaryTest", < <"q", q>, <"size", size>, <"n", n>, <"m", m> >, "Bijection test failed: the round-trip n -> seq -> m was not exact.");
        end if;
    end for;
    printf "Bijection test passed for all n in [0..%o] over GF(%o) with size = %o.\n", q^size - 1, q, size;
end procedure;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_BijectionqaryTest(q,size)", "Tests the bijections MF_IntToqary(n,q,size) and MF_qaryToInt(seq,q) between integers and q-ary sequences of given size.", "TEST", "\tq: integer,\n\tsize: integer.">
);

function MF_IntToFq(n, q)
    /*
        Converts an integer n to a vector in GF(q).
        Details:
              [0..q-1] -> GF(q)
                     0 -> 0
            non-zero n -> primitive element ^ (n-1)
    */
    if n eq 0 then
        return GF(q)!0;
    end if;
    return PrimitiveElement(GF(q))^(n - 1);
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntToFq(n,q)", "Converts an integer n to a vector in GF(q) via the function\n\t[0..q-1] -> GF(q),\n\t0 -> 0,\n\tnon-zero n -> primitive element ^ (n-1).", "BIJCTNS", "\tn: integer,\n\tq: prime power.">
);

function MF_FqtoInt(x)
    /*
        Converts a vector x in GF(q) to an integer.
        Details:
              GF(q) -> [0..q-1]
                     0 -> 0
            non-zero x -> discrete log base primitive element + 1
    */
    q := #(Parent(x));
    if x eq GF(q)!0 then
        return 0;
    end if;
    return Log(x) + 1;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_FqtoInt(x)", "Converts a vector x in GF(q) to an integer via the function\n\tGF(q) -> [0..q-1],\n\t0 -> 0,\n\tnon-zero x -> discr log base primitive element + 1.", "BIJCTNS", "\tx: element of GF(q).">
);

procedure MF_BijectionFieldTest(q)
    /*
        Tests the bijection between integers and vectors in GF(q).
    */
    for n in [0..q - 1] do
        printf "n = %o: ", n;
        x := MF_IntToFq(n, q);
        printf "x = %o; ", x;
        m := MF_FqtoInt(x);
        printf "m = %o\n", m;
        if n ne m then
            error MAGMAFUNCTIONS_FormatError("MF_BijectionFieldTest", < <"q", q>, <"n", n>, <"m", m> >, "Bijection test failed: the round-trip n -> x -> m was not exact.");
        end if;
    end for;
    printf "Bijection test passed for all n in [0..%o] over GF(%o).\n", q - 1, q;
end procedure;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_BijectionFieldTest(q)", "Tests the bijections MF_IntToFq(n,q) and MF_FqtoInt(x) between integers and vectors in GF(q) for n in [0..q-1].", "TEST", "\tq: prime power.">
);


function MF_IntToVSpace(n, q, Vdim)
    /*
        Converts an integer 0 <= n < q^(Vdim) to a vector in VectorSpace(GF(q),Vdim).
        Details:
                [0..Vdim-1] -> VectorSpace(GF(q),Vdim)
                n = sum_{i=0}^{Vdim-1} a_i * (q^(i)) -> (...,MF_IntToFq(a_i,q),...)
    */
    seq := MF_IntToqary(n, q, Vdim);
    x := VectorSpace(GF(q), Vdim)!0;
    for i in [1..Vdim] do
        x[i] := MF_IntToFq(seq[i], q);
    end for;
    return x;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntToVSpace(n,q,Vdim)", "Converts an integer 0 <= n < q^(Vdim) to a vector in VectorSpace(GF(q),Vdim) using the function\n\t[0..q^Vdim-1] -> VectorSpace(GF(q),Vdim),\n\tn = sum_{i=0}^{Vdim-1} a_i * (q^(i)) -> (...,IntToFq(a_i,q),...).", "BIJCTNS", "\tn: integer,\n\tq: prime power,\n\tVdim: positive integer.">
);

function MF_VSpaceToInt(x)
    /*
        Converts a vector x in Parent(x)=VectorSpace(GF(q),Vdim) to an integer.
        Details:
                VectorSpace(GF(q),Vdim) -> [0..Vdim-1]
                (x_1,...,x_k) -> n = sum_{i=0}^{Vdim-1} FqtoInt(x_i) * (q^(i))
    */
    q := #(Parent(x[1]));
    return &+ [MF_FqtoInt(x[i]) * (q^(i - 1)) : i in [1..Dimension(Parent(x))]];
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_VSpaceToInt(x)", "Converts a vector x in Parent(x)=VectorSpace(GF(q),Vdim) to an integer using the function\n\tVectorSpace(GF(q),Vdim) -> [0..Vdim-1],\n\t(x_1,...,x_k) -> n = sum_{i=0}^{Vdim-1} MF_FqtoInt(x_i) * (q^(i))", "BIJCTNS", "\tx: element of VectorSpace(GF(q),Vdim).">
);

procedure MF_BijectionTest()
    /*
        Tests the bijection between integers and vectors in X.
    */
    theq := Random([2, 3, 4, 5]);
    Vdim := Random([2..5]);
    for n in [0..theq^Vdim - 1] do
        printf "n = %o: ", n;
        x := MF_IntToVSpace(n, theq, Vdim);
        printf "x = %o; ", x;
        m := MF_VSpaceToInt(x);
        printf "m = %o\n", m;
        if n ne m then
            error MAGMAFUNCTIONS_FormatError("MF_BijectionTest", < <"q", theq>, <"Vdim", Vdim>, <"n", n>, <"m", m> >, "Bijection test failed: the round-trip n -> x -> m was not exact.");
        end if;
    end for;
    printf "Bijection test passed for all n in [0..%o].\n", theq^Vdim - 1;
end procedure;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_BijectionTest()", "Tests the bijections MF_IntToVSpace(n,q,Vdim) and MF_VSpaceToInt(x) between integers and vectors in VectorSpace(GF(q),Vdim) for n in [0..q^Vdim-1] with random q in [2..5] and random Vdim in [2..5].", "TEST", "\t*no parameter*">
);

function MF_IntToIntTuple(N,i)
    /*
        Given N = [n1,...,nk] a sequence of positive integers and i an integer in [0..n1*...*nk-1], returns the unique tuple (i1,...,ik) such that i = sum_{j=1}^k (ij-1) * (n1*...*n(j-1)).
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_IntToIntTuple", < <"N", N>, <"i", i> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if exists(j){ j : j in [1..#N] | N[j] le 0 } then
        error MAGMAFUNCTIONS_FormatError("MF_IntToIntTuple", < <"N", N>, <"i", i> >, "All entries of N must be positive integers.");
    end if;
    if i lt 0 or i ge &*N then
        error MAGMAFUNCTIONS_FormatError("MF_IntToIntTuple", < <"N", N>, <"i", i> >, "i must be in the interval [0..n1*...*nk-1] where N = [n1,...,nk].");
    end if;
    res := [];
    for j in [#N..1 by -1] do
        res[j] := (i mod N[j]) + 1;
        i := Floor(i / N[j]);
    end for;
    return res;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntToIntTuple(N,i)", "Given N = [n1,...,nk] a sequence of positive integers and i an integer in [0..n1*...*nk-1], returns the unique tuple (i1,...,ik) such that i = sum_{j=1}^k (ij-1) * (n1*...*n(j-1)).", "BIJCTNS", "\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\ti: integer.">
);
function MF_IntTupleToInt(N,i)
    /*
        Given N = [n1,...,nk] a sequence of positive integers and i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the unique integer in [0..n1*...*nk-1] corresponding to the tuple (i1,...,ik) via the function i = sum_{j=1}^k (ij-1) * (n1*...*n(j-1)).
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_IntTupleToInt", < <"N", N>, <"i", i> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if exists(j){ j : j in [1..#N] | N[j] le 0 } then
        error MAGMAFUNCTIONS_FormatError("MF_IntTupleToInt", < <"N", N>, <"i", i> >, "All entries of N must be positive integers.");
    end if;
    if exists(j){ j : j in [1..#i] | i[j] lt 1 or i[j] gt N[j] } then
        error MAGMAFUNCTIONS_FormatError("MF_IntTupleToInt", < <"N", N>, <"i", i> >, "All entries of i must be in the range [1..nj] where N = [n1,...,nk].");
    end if;
    if #N ne #i then
        error MAGMAFUNCTIONS_FormatError("MF_IntTupleToInt", < <"N", N>, <"i", i> >, "N and i must have the same length.");
    end if;
    res := 0;
    i_from_zero := [i[j] - 1 : j in [1..#i]];
    for j in [1..#N] do
        res +:= i_from_zero[j] * &*([1] cat [N[t] : t in [j+1..#N]]); 
    end for;
    return res;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntTupleToInt(N,i)", "Given N = [n1,...,nk] a sequence of positive integers and i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the unique integer in [0..n1*...*nk-1] corresponding to the tuple (i1,...,ik) via the function i = sum_{j=1}^k (ij-1) * (n1*...*n(j-1)).", "BIJCTNS", "\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\ti = [i1,...,ik]: sequence of integers.">
);

procedure MF_BijectionIntTupleTest(N)
    /*
        Tests the bijection between integers and tuples of integers defined by MF_IntToIntTuple and MF_IntTupleToInt for a given N = [n1,...,nk].
    */
    total := &*N;
    for i in [0..total - 1] do
        printf "i = %o: ", i;
        tuple := MF_IntToIntTuple(N, i);
        printf "tuple = %o; ", tuple;
        m := MF_IntTupleToInt(N, tuple);
        printf "m = %o\n", m;
        if i ne m then
            error MAGMAFUNCTIONS_FormatError("MF_BijectionIntTupleTest", < <"N", N>, <"i", i>, <"m", m> >, "Bijection test failed: the round-trip i -> tuple -> m was not exact.");
        end if;
    end for;
    printf "Bijection test passed for all i in [0..%o] where N = %o.\n", total - 1, N;
end procedure;








//===========================================================
//          LINEAR ALGEBRA
//===========================================================

function MF_RandomBasisOfTheField(Fn, F)
    /*
        Returns a uniformly chosen at random basis of the extension Fn over F for Fn a finite field extension of F.
    */
    if Type(Fn) ne FldFin or Type(F) ne FldFin then
        error MAGMAFUNCTIONS_FormatError("MF_RandomBasisOfTheField", < <"Fn", Fn>, <"F", F> >, "Fn and F must be finite fields.");
    end if;
    if not IsDivisibleBy(#Fn, #F) then
        error MAGMAFUNCTIONS_FormatError("MF_RandomBasisOfTheField", < <"Fn", Fn>, <"F", F> >, "Fn must be a finite field extension of F.");
    end if;
    Fnvs, phi := VectorSpace(Fn, F);
    n := Dimension(Fnvs);
    B := [Fnvs.i : i in [1..n]];
    P := Random(GL(n, F));
    rdmB := [ &+[P[i][j] * B[j] : j in [1..n]] : i in [1..n]];
    return [Inverse(phi)(rdmB[i]) : i in [1..n]];
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_RandomBasisOfTheField(Fn,F)", "Returns a uniformly chosen at random basis of the extension Fn over F for Fn a finite field extension of F.", "LINALG", "\tFn: finite field,\n\tF: finite field.">
);

function MF_Moore(alpha,q : nbcol:="not_specified")
    /*
        Given alpha a sequence of elements in a finite field, given q an integer, returns the Moore matrix of alpha with respect to q, i.e. the matrix 
        
        alpha_1  alpha_1^q   ...   alpha_1^(q^(k-1))
        alpha_2  alpha_2^q   ...   alpha_2^(q^(k-1))
         ...       ...       ...        ...
        alpha_n  alpha_n^q   ...   alpha_n^(q^(k-1))
        
        where k is 
          [if nbcol unspecified] the degree of the field extension of elements of alpha over GF(q), or
          [if nbcol specified] the value of nbcol.
    */

    if Type(alpha) ne SeqEnum then
        error MAGMAFUNCTIONS_FormatError("MF_Moore", < <"alpha", alpha>, <"q", q>, <"nbcol", nbcol> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    if #alpha eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_Moore", < <"alpha", alpha>, <"q", q>, <"nbcol", nbcol> >, "alpha must be a non-empty sequence of elements in a finite field.");
    end if;
    if Type(alpha[1]) ne FldFinElt then
        error MAGMAFUNCTIONS_FormatError("MF_Moore", < <"alpha", alpha>, <"q", q>, <"nbcol", nbcol> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    Fn := Parent(alpha[1]);
    
    if Type(nbcol) ne RngIntElt and (Type(nbcol) ne MonStgElt or nbcol ne "not_specified") then
        error MAGMAFUNCTIONS_FormatError("MF_Moore", < <"alpha", alpha>, <"q", q>, <"nbcol", nbcol> >, "nbcol must be an integer.");
    end if;

    if Type(nbcol) eq MonStgElt and nbcol eq "not_specified" then
        k := Degree(Fn, GF(q));
    else
        k := nbcol;
    end if;

    M := ZeroMatrix(Fn, #alpha, k);
    for i in [1..#alpha] do
        for j in [1..k] do
            M[i][j] := alpha[i]^(q^(j-1));
        end for;
    end for;

    return M;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_Moore(alpha,q : nbcol)", "Given alpha a sequence of elements in a finite field, given q an integer, returns the Moore matrix of alpha with respect to q.", "LINALG", "\talpha: sequence of elements in a finite field,\n\tq: integer,\n\tnbcol: [optional] integer specifying the number of columns of the Moore matrix.">
);

function MF_Dickson(alpha,q)
    /*
        Given alpha = [alpha_1,...,alpha_n] a sequence of elements in a finite field, given q an integer dividing #Parent(alpha[1]), returns the Dickson matrix of alpha with respect to q, i.e. the matrix

        alpha_1  alpha_(n-1)^q   alpha_(n-2)^(q^2)   ...   alpha_2^(q^(n-1))
        alpha_2  alpha_1^q       alpha_(n-1)^(q^2)   ...   alpha_3^(q^(n-1))
         ...       ...             ...               ...    ...
        alpha_n  alpha_(n-1)^q   alpha_(n-2)^(q^2)   ...   alpha_1^(q^(n-1))  

    */
    if Type(alpha) ne SeqEnum then
        error MAGMAFUNCTIONS_FormatError("MF_Dickson", < <"alpha", alpha>, <"q", q> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    if #alpha eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_Dickson", < <"alpha", alpha>, <"q", q> >, "alpha must be a non-empty sequence of elements in a finite field.");
    end if;
    if Type(alpha[1]) ne FldFinElt then
        error MAGMAFUNCTIONS_FormatError("MF_Dickson", < <"alpha", alpha>, <"q", q> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    Fn := Parent(alpha[1]);
    if not IsDivisibleBy(#Fn, q) then
        error MAGMAFUNCTIONS_FormatError("MF_Dickson", < <"alpha", alpha>, <"q", q> >, "q must divide the order of the finite field containing the elements of alpha.");
    end if;

    n := #alpha;
    M := ZeroMatrix(Fn, n, n);
    for i in [1..#alpha] do
        for j in [1..n] do
            M[i][j] := alpha[i]^(q^(j-1));
        end for;
    end for;

    D := ZeroMatrix(Fn, n, n);
    //Now shift the j-th column down by j-1 positions.
    for j in [1..n] do
        for i in [1..n] do
            D[i][j] := M[ (i - j) mod n +1][j];
        end for;
    end for;
    return D;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_Dickson(alpha,q)", "Given alpha = [alpha_1,...,alpha_n] a sequence of elements in a finite field, given q an integer dividing #Parent(alpha[1]), returns the Dickson matrix of alpha with respect to q.", "LINALG", "\talpha: sequence of elements in a finite field,\n\tq: integer.">
);

function MF_DualBasis(alpha)
    /*
        Given alpha = [alpha_1,...,alpha_n] a sequence of elements forming a GF(q) basis of GF(q^n), returns the dual basis beta = [beta_1,...,beta_n] such that Tr(alpha_i * beta_j) = delta_{ij} for all i,j in [1..n].
    */
    if Type(alpha) ne SeqEnum then
        error MAGMAFUNCTIONS_FormatError("MF_DualBasis", < <"alpha", alpha> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    if #alpha eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_DualBasis", < <"alpha", alpha> >, "alpha must be a non-empty sequence of elements in a finite field.");
    end if;
    if Type(alpha[1]) ne FldFinElt then
        error MAGMAFUNCTIONS_FormatError("MF_DualBasis", < <"alpha", alpha> >, "alpha must be a sequence of elements in a finite field.");
    end if;
    Fn := Parent(alpha[1]);
    qn := #Fn;
    n := #alpha;
    q := Floor(qn^(1/n));
    if q^n ne qn then
        error MAGMAFUNCTIONS_FormatError("MF_DualBasis", < <"alpha", alpha> >, "The elements of alpha must be in a finite field GF(q^n) for some prime power q and positive integer n.");
    end if;
    M := ZeroMatrix(Fn, #alpha, n);
    for i in [1..#alpha] do
        for j in [1..n] do
            M[i][j] := alpha[i]^(q^(j-1));
        end for;
    end for;
    if Determinant(M) eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_DualBasis", < <"alpha", alpha> >, "The elements of alpha must form a basis of GF(q^n) over GF(q).");
    end if;
    Minv := M^-1;
    //Minv = Transpose( MF_Moore(beta,q) ) therefore beta is the first row of Minv.
    beta := [Minv[1][j] : j in [1..n]];
    return beta;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_DualBasis(alpha)", "Given alpha = [alpha_1,...,alpha_n] a sequence of elements forming a GF(q) basis of GF(q^n), returns the dual basis beta = [beta_1,...,beta_n] such that Tr(alpha_i * beta_j) = delta_{ij} for all i,j in [1..n].", "LINALG", "\talpha: sequence of elements in a finite field.">
);





function AUXILARY_RankMatrixSubspaceBruteForce(subsp)
    /*
        AUXILARY FUNCTION!
        Given subsp a subspace of KMatrixSpace(F,m,n) with F a finite field, returns the rank distribution of the matrices in subsp, i.e. the sequence [a_0,...,a_min(m,n)] where a_r is the number of matrices in subsp of rank r. Brute force.
    */
    rank_dist := [0 : i in [0..Min(Nrows(subsp!0), Ncols(subsp!0))]];
    for M in subsp do
        r := Rank(M);
        rank_dist[r+1] +:= 1;
    end for;
    return rank_dist;
end function;
function AUXILARY_RankMatrixSubspaceViaMoments(subsp)
    /*
        AUXILARY FUNCTION!
        Given subsp a subspace of KMatrixSpace(F,m,n) with F a finite field, returns the rank distribution of the matrices in subsp, i.e. the sequence [a_0,...,a_min(m,n)] where a_r is the number of matrices in subsp of rank r. Computed via binomial moments.
        Assumed m <= n.    
    */
    //Compute the binomial moments of subsp., that is the sequence [b_0,...,b_min(m,n)] where b_r is the sum of   |subsp cap V otimes Fq^n| for all r-dimensional subspaces V of Fq^m.


    m := Nrows(subsp!0);
    n := Ncols(subsp!0);
    F := Parent((subsp!0)[1,1]);
    MMM := KMatrixSpace(F, m, n);
    q := #F;
    binomial_moments := [0 : i in [0..Min(m,n)]];

    //Go through all subspaces of Fq^m of dimension r for r in [0..m]. That is go through all reduced row echelon form matrices of size r x m for r in [0..m]. 
    for r in [0..m] do

        for pivotcols in Subsets({1..m}, r) do
            pivotcols_seq := Sort(Setseq(pivotcols));
            
            nb_entries_to_fill := 0;
            pivots_encoutered := 0;
            for j in [1..m] do
                if j in pivotcols_seq then
                    pivots_encoutered +:= 1;
                else
                    nb_entries_to_fill +:= pivots_encoutered;
                end if;
            end for; 

            for entries in VectorSpace(GF(q), nb_entries_to_fill) do
                M := ZeroMatrix(GF(q), r, m);
                pivots_encoutered := 0;
                entry_index := 1;
                for j in [1..m] do
                    if j in pivotcols_seq then
                        pivots_encoutered +:= 1;
                        M[pivots_encoutered, j] := 1;
                    else
                        for i in [1..pivots_encoutered] do
                            M[i, j] := entries[entry_index];
                            entry_index +:= 1;
                        end for;
                    end if;
                end for;

                //Now M is a r x m matrix in reduced row echelon form.
                V := RowSpace(M);


                //ACTUAL COMPUTATION: ADD TO binomial_moments[r+1] the number of matrices in subsp cap V otimes Fq^n.
                AmbRow := VectorSpace(F, n);
                VotimesFqn_gens := { Matrix(F,m,n,ElementToSequence(TensorProduct(v, AmbRow.i))) : v in Basis(V), i in [1..n] };
                VotimesFqn := sub< MMM | VotimesFqn_gens >;
                binomial_moments[r+1] +:= q^Dimension(subsp meet VotimesFqn);
            end for;
        end for;
    end for;

    //Now recover the rank distribution from the binomial moments. We know that binomial_moments[r+1] = sum_{j=0}^{r} rank_dist[r+1] * MF_GBC(q, m-j, r-j) for r in [0..m]. 
    BinomMat := ZeroMatrix(RationalField(), m+1, m+1);
    for r in [0..m] do
        for j in [0..r] do
            BinomMat[r+1][j+1] := MF_GBC(q, m-j, r-j);
        end for;
    end for;
    BinomMoms := VectorSpace(RationalField(), m+1)!binomial_moments;
    RankDist := BinomMoms * Transpose(BinomMat^-1);
    return [Round(RankDist[i]) : i in [1..m+1]];
end function;
procedure Test_AUXILARY_RankMatrixSubspace()
    q := Random([2, 3, 4, 5]);
    m := Random([2..4]);
    n := Random([m..4]);
    k := Random([1..m*n-1]);
    while q^k gt 100000 do
        q := Random([2, 3, 4, 5]);
        m := Random([2..4]);
        n := Random([m..4]);
        k := Random([1..m*n-1]);
    end while;
    MMM := KMatrixSpace(GF(q), m, n);
    subsp := sub<MMM | [Random(MMM) : i in [1..k]]>;
    rank_dist_bf := AUXILARY_RankMatrixSubspaceBruteForce(subsp);
    rank_dist_mom := AUXILARY_RankMatrixSubspaceViaMoments(subsp);
    if rank_dist_bf ne rank_dist_mom then
        error MAGMAFUNCTIONS_FormatError("Test_AUXILARY_RankMatrixSubspace", < <"q", q>, <"m", m>, <"n", n>, <"k", k>, <"subsp", subsp>, <"rank_dist_bf", rank_dist_bf>, <"rank_dist_mom", rank_dist_mom> >, "Rank distribution computed by brute force and by binomial moments do not match.");
    end if;
    printf "Test_AUXILARY_RankMatrixSubspace passed for q = %o, m = %o, n = %o, k = %o.\n", q, m, n, k;
end procedure;
function MF_RankDistributionMatrixSubspace(subsp)
    /*
        Given subsp a subspace of KMatrixSpace(F,m,n) with F a finite field, returns the rank distribution of the matrices in subsp, i.e. the sequence [a_0,...,a_min(m,n)] where a_r is the number of matrices in subsp of rank r. If k is the dimension of subsp and m<=n, then the result is computed using the following technique:
           - For simple cases (k=0, k=1, m=1, k=m*n), the result is computed directly.
           - If k < m^2/4, then the result is computed by enumaration of all matrices in subsp.
           - If m^2/4 <= k <= m*n/2, then the result is computed by first computing the binomial moments of subsp via linear equations and then recovering the rank distribution from the binomial moments.
           - If m*n/2 < k <= m*n - m^2/4, then the result is computed by first computing the binomial moments of subsp dual, recovering the rank distribution of subsp dual from the binomial moments and then recovering the rank distribution of subsp from the rank distribution of subsp dual with MacWilliams identity.
           - If k > m*n - m^2/4, then the result is computed by enumaration of all matrices in subsp dual and then recovering the rank distribution of subsp from the rank distribution of subsp dual with MacWilliams identity. 
    */

    if Type(subsp) ne ModMatFld then
        error MAGMAFUNCTIONS_FormatError("MF_RankDistributionMatrixSubspace", < <"subsp", subsp> >, "subsp must be a subspace of KMatrixSpace(F,m,n) with F a finite field.");
    end if;
    MMM := Generic(subsp);
    F := Field(MMM);
    if Type(F) ne FldFin then
        error MAGMAFUNCTIONS_FormatError("MF_RankDistributionMatrixSubspace", < <"subsp", subsp> >, "subsp must be a subspace of KMatrixSpace(F,m,n) with F a finite field.");
    end if;
    q := #F;
    m := Nrows(MMM!0);
    n := Ncols(MMM!0);
    
    if m gt n then
        MMMt := KMatrixSpace(F, n, m);
        sbst := sub<MMMt | [Transpose(M) : M in Basis(subsp)]>;
        return MF_RankDistributionMatrixSubspace(sbst);
    end if;

    //ASSUME THAT m <= n.
    rank_dist := [0 : i in [0..Min(m,n)]];
    rank_dist[1] := 1; //The zero matrix is always in the subspace.

    //Simple cases
    if Dimension(subsp) eq 0 then
        return rank_dist;
    end if;
    if m eq 1 then
        rank_dist[2] := #subsp - 1;
        return rank_dist;
    end if;
    if Dimension(subsp) eq 1 then
        M := subsp.1;
        r := Rank(M);
        rank_dist[r+1] := #subsp - 1;
        return rank_dist;
    end if;
    if Dimension(subsp) eq m*n then
        for r in [0..Min(m,n)] do
            rank_dist[r+1] := MF_NbMatrixRank(n, m, q, r);
        end for;
        return rank_dist;
    end if;

    k := Dimension(subsp);
    
    if k lt m^2/4 then
        return AUXILARY_RankMatrixSubspaceBruteForce(subsp);
    end if;
    if k le m*n/2 then
        return AUXILARY_RankMatrixSubspaceViaMoments(subsp);
    end if;

    MMM_vect := VectorSpace(F, m*n);
    subsp_vect := sub<MMM_vect |{ ElementToSequence(M) : M in Basis(subsp)}>;
    subsp_dual_vect := Nullspace(Transpose(Matrix(Basis(subsp_vect))));
    subsp_dual := sub<MMM | { Matrix(F, m, n, ElementToSequence(v)) : v in Basis(subsp_dual_vect)}>;

    if k le m*n - m^2/4 then
        rank_dist_dual := AUXILARY_RankMatrixSubspaceViaMoments(subsp_dual);
    else
        rank_dist_dual := AUXILARY_RankMatrixSubspaceBruteForce(subsp_dual);
    end if;

    //Now MacWilliams : with m<=n we have 
    // rank_dist[r+1] = 1/|subsp_dual| * sum_{j=0}^{m} rank_dist_dual[j+1] * sum_{L = 0}^m (-1)^(r-L) * q^(nL + binomial(L,2)) * MF_GBC(q, m-L, m-r) * MF_GBC(q, m-j,L) for r in [0..m].

    for r in [0..m] do
        rank_dist[r+1] := &+ [ rank_dist_dual[j+1] * &+[ (-1)^(r-L) * q^(n*L + Binomial(r-L,2)) * MF_GBC(q, m-L, m-r) * MF_GBC(q, m-j,L) : L in [0..m] ] : j in [0..m] ] / #subsp_dual;
    end for;

    return rank_dist;

end function;
procedure Test_MF_RankDistributionMatrixSubspace()
    q := Random([2, 3, 4, 5, 7 , 8, 9, 11]);
    m := Random([2..10]);
    n := Random([m..10]);
    k := Random([1..m*n-1]);
    while q^k gt 1000000 do
        q := Random([2, 3, 4, 5 , 7 , 8, 9, 11]);
        m := Random([2..10]);
        n := Random([m..10]);
        k := Random([1..m*n-1]);
    end while;
    MMM := KMatrixSpace(GF(q), m, n);
    subsp := sub<MMM | [Random(MMM) : i in [1..k]]>;
    time rank_dist := MF_RankDistributionMatrixSubspace(subsp);
    time rank_dist_bf := AUXILARY_RankMatrixSubspaceBruteForce(subsp);
    if rank_dist ne rank_dist_bf then
        error MAGMAFUNCTIONS_FormatError("Test_MF_RankDistributionMatrixSubspace", < <"q", q>, <"m", m>, <"n", n>, <"k", k>, <"subsp", subsp>, <"rank_dist", rank_dist>, <"rank_dist_bf", rank_dist_bf> >, "Rank distribution computed by MF_RankDistributionMatrixSubspace and by brute force do not match.");
    end if;
    printf "Test_MF_RankDistributionMatrixSubspace passed for q = %o, m = %o, n = %o, k = %o.\n", q, m, n, k;
end procedure;






function MF_FirstHyperdet(TensorAsVector,n)
    /*
    Computes the first Cayley hyperdeterminant of an n x n x n tensor given as a vector of size n^3.
    */
    if n lt 1 then
        error MAGMAFUNCTIONS_FormatError("MF_FirstHyperdet", < <"TensorAsVector", TensorAsVector>, <"n", n> >, "n must be a positive integer.");
    end if;
    theRing := Parent(TensorAsVector);
    Indexes := {Integers() | x : x in [1..n]};
    Sn := Sym(Indexes);

    CutSizesOfT := [];
    for i in [1..n] do
        CutSizesOfT[i] := n*n;
    end for;

    Slices := Partition(TensorAsVector,CutSizesOfT);

    res := theRing ! 0;
    for s in Sn do
        for t in Sn do
            Prod := Sign(s*t);
            for i in [1..n] do
                Prod := Prod* (theRing ! Slices[i][n*(i^s-1)+i^t]);
            end for;
            res := res + Prod;
        end for;
    end for;

    return(res);
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_FirstHyperdet(TensorAsVector,n)", "Computes the first Cayley hyperdeterminant of an n x n x n tensor given as a vector of size n^3.", "LINALG", "\tTensorAsVector: vector of size n^3 representing the entries of the tensor,\n\tn: positive integer.">
);

function MF_TensorProduct(T)
    /*
        Given a tuple T = <T1,...,Tk> of vectors/vector-spaces/vector-subspaces over the same field, 
        returns the tensor product T1 otimes ... otimes Tk as a vector/vector-space.
        If Ti is in VectorSpace(F,ni) for i in [1..k], then the output is in VectorSpace(F, n1*...*nk).
        If Ti is a subspace of VectorSpace(F,ni) for i in [1..k], then the output is a subspace of VectorSpace(F, n1*...*nk).
        This function is compatible with the other tensor functions in this package.
    */
    if #T eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_TensorProduct", < <"T", T> >, "T must be a non-empty sequence of vectors.");
    end if;
    if #T eq 1 then
        return T[1];
    end if;
    return TensorProduct(T[1], MF_TensorProduct(<T[i] : i in [2..#T]>));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorProduct(T)", "Given a tuple T = <T1,...,Tk> of vectors/vector-spaces/vector-subspaces over the same field, returns the tensor product T1 otimes ... otimes Tk as a vector/vector-space.", "LINALG", "\tT: tuple of vectors/vector-spaces/vector-subspaces.">
);

function MF_KroneckerProduct(T)
    /*
        Given a tuple T = <T1,...,Tk> of vectors/vector-spaces/vector-subspaces/matrices over the same field, 
        returns the tensor product T1 otimes ... otimes Tk as a vector/vector-space.
        If Ti is in VectorSpace(F,ni) for i in [1..k], then the output is in VectorSpace(F, n1*...*nk).
        If Ti is a subspace of VectorSpace(F,ni) for i in [1..k], then the output is a subspace of VectorSpace(F, n1*...*nk).
        This function is compatible with the other tensor functions in this package.
        If Ti is a matrix in M_{mi,ni}(F) for i in [1..k], then the output is a matrix in M_{m1*...*mk, n1*...*nk}(F).
    */
    if #T eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_KroneckerProduct", < <"T", T> >, "T must be a non-empty sequence of vectors.");
    end if;
    if #T eq 1 then
        return T[1];
    end if;
    return KroneckerProduct(T[1], MF_KroneckerProduct(<T[i] : i in [2..#T]>));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_KroneckerProduct(T)", "Given a tuple T = <T1,...,Tk> of vectors/vector-spaces/vector-subspaces/matrices over the same field, returns the tensor product T1 otimes ... otimes Tk as a vector/vector-space.", "LINALG", "\tT: tuple of vectors/vector-spaces/vector-subspaces/matrices.">
);
procedure test_MF_KroneckerProduct_MF_TensorProduct_compatibility()
    /*
        Takes M and N tuples of integer of same size, F a field, and tests the following
        compatibility between MF_KroneckerProduct and MF_TensorProduct:
              OTIMES_i u_i * OTIMES_i P_i = OTIMES_i (u_i * P_i)
        so takes P_i a matrix in M_{mi,ni}(F) and u_i a vector in VectorSpace(F,ni) for i in [1..k], 
        and checks that the two sides of the equation are equal.
    */
    for test in [1..1000] do
        F := GF(Random([2,3,4,5]));
        k := Random([2..5]);
        N := [Random([2..5]) : i in [1..k]];
        M := [Random([2..5]) : i in [1..k]];
        PP := <Random(KMatrixSpace(F, M[i], N[i])) : i in [1..k]>;
        uu := <Random(VectorSpace(F, M[i])) : i in [1..k]>;

        Pten := MF_KroneckerProduct(PP);
        uten := MF_TensorProduct(uu);
        LeftHS := uten * Pten;
        RightHS := MF_TensorProduct(<uu[i] * PP[i] : i in [1..k]>);
        if LeftHS ne RightHS then
            error MAGMAFUNCTIONS_FormatError("test_MF_KroneckerProduct_MF_TensorProduct_compatibility", < <"F", F>, <"k", k>, <"N", N>, <"M", M>, <"PP", PP>, <"uu", uu> >, "Compatibility test failed: the two sides of the equation OTIMES_i u_i * OTIMES_i P_i = OTIMES_i (u_i * P_i) were not equal.");
        end if;
    end for;
    printf "Compatibility test passed for 1000 random tests.\n";
end procedure;

function MF_Segre(N,q)
    /*
        Given N = [n1,...,nk] a sequence of positive integers and q a prime power, returns the Segre variety as a set of elements in VectorSpace(GF(q), n1*...*nk).
    */
    U := <{1..q^N[1] -1}>;
    for j in [2..#N] do
        Ui_int := {q^(N[j]-1)} join &join[{q^r*(1+q*i) : i in [0..q^(N[j]-r-1)-1]} : r in [0..N[j]-2]];
        Append(~U, Ui_int);
    end for;
    
    S := {};
    for u_int in CartesianProduct(U) do
        x := MF_TensorProduct(<MF_IntToVSpace(u_int[j], q, N[j]) : j in [1..#N]>);
        Include(~S, x);
    end for;

    return S;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_Segre(N,q)", "Given N = [n1,...,nk] a sequence of positive integers and q a prime power, returns the Segre variety as a set of elements in VectorSpace(GF(q), n1*...*nk).", "LINALG", "\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\tq: prime power.">
);

function MF_ElementaryTensor(N,F,i)
    /*
        Given N = [n1,...,nk] a sequence of positive integers,
        given F a field and given i = [i1,...,ik] a sequence of integers 
        such that ij in [1..nj] for j in [1..k], returns the elementary tensor e_{i1} otimes ... otimes e_{ik} where {e_1,...,e_nj} is the canonical basis of VectorSpace(F,nj).
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_ElementaryTensor", < <"N", N>, <"F", F>, <"i", i> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if exists(j){ j : j in [1..#N] | N[j] le 0 } then
        error MAGMAFUNCTIONS_FormatError("MF_ElementaryTensor", < <"N", N>, <"F", F>, <"i", i> >, "All entries of N must be positive integers.");
    end if;
    if exists(j){ j : j in [1..#i] | i[j] lt 1 or i[j] gt N[j] } then
        error MAGMAFUNCTIONS_FormatError("MF_ElementaryTensor", < <"N", N>, <"F", F>, <"i", i> >, "All entries of i must be in the range [1..nj] where N = [n1,...,nk].");
    end if;
    if #N ne #i then
        error MAGMAFUNCTIONS_FormatError("MF_ElementaryTensor", < <"N", N>, <"F", F>, <"i", i> >, "N and i must have the same length.");
    end if;
    return MF_TensorProduct(<VectorSpace(F, N[j]).(i[j] ) : j in [1..#N]>);
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_ElementaryTensor(N,F,i)", "Given N = [n1,...,nk] a sequence of positive integers, given F a field and given i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the elementary tensor e_{i1} otimes ... otimes e_{ik} where {e_1,...,e_nj} is the canonical basis of VectorSpace(F,nj).", "LINALG", "\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\tF: field,\n\ti = [i1,...,ik]: sequence of integers.">
);
procedure MF_PrintTheCoordinates(N)
    /*
        Given N = [n1,...,nk] a sequence of positive integers, returns a sequence of n1*...*nk sequences of the form [i1,...,ik] with ij in [1..nj] for j in [1..k], such that if [i1,...,ik] is the j-th sequence in the output, then MF_ElementaryTensor(N,F,[i1,...,ik]) is the j-th element of the canonical basis of VectorSpace(F,n1*...*nk) for any field F.
    */
    F := GF(2);
    Res := [[-1 : i in [1..#N]] : j in [1..&*N]];
    for i_int in [1..&*N] do
        i := MF_IntToIntTuple(N, i_int - 1);
        elem := MF_ElementaryTensor(N, F, i);
        j := 1;
        while elem[j] eq 0 do
            j +:= 1;
        end while;
        Res[j] := i;
    end for;
    
    for j in [1..#Res] do
        printf "%o (inttuple+1=%o) : %o\n", j, MF_IntTupleToInt(N, Res[j])+1, Res[j];
    end for;
end procedure;

function MF_TensorCoordToInt(N,i)
    /*
        Given N = [n1,...,nk] a sequence of positive integers, given i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the integer in [1..n1*...*nk] such that for each tensor Ten in VectorSpace(F,n1*...*nk) for some field F, its coefficient at the inputed coordinate i is exacly Ten[j].
    */
    return MF_IntTupleToInt(N, i) + 1;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorCoordToInt(N,i)", "Given N = [n1,...,nk] a sequence of positive integers, given i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the integer in [1..n1*...*nk] such that for each tensor Ten in VectorSpace(F,n1*...*nk) for some field F, its coefficient at the inputed coordinate i is exacly Ten[j].", "LINALG", "\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\ti = [i1,...,ik]: sequence of integers.">
);

function MF_TensorCoefficient(Ten,N,i)
    /*
        Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, given i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the coefficient of the elementary tensor e_{i1} otimes ... otimes e_{ik} in the expression of Ten in the basis of such tensors.
    */
    i_int := MF_IntTupleToInt(N, i) +1;
    return Ten[i_int];
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorCoefficient(Ten,N,i)", "Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, given i = [i1,...,ik] a sequence of integers such that ij in [1..nj] for j in [1..k], returns the coefficient of the elementary tensor e_{i1} otimes ... otimes e_{ik} in the expression of Ten in the basis of such tensors.", "LINALG", "\tTen: tensor in VectorSpace(F,n1*...*nk),\n\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\ti = [i1,...,ik]: sequence of integers.">
);
procedure MF_TensorCoefficientTest()
    for test in [1..10] do
        k := Random([1..5]);
        N := [Random([2..5]) : i in [1..k]];
        F := GF(2);
        i := [Random([1..N[j]]) : j in [1..k]];
        Ten := MF_ElementaryTensor(N, F, i);
        if MF_TensorCoefficient(Ten, N, i) ne 1 then
            error MAGMAFUNCTIONS_FormatError("MF_TensorCoefficientTest", < <"N", N>, <"i", i>, <"Ten", Ten> >, "Tensor coefficient test failed: the coefficient of the elementary tensor in its own expression was not 1.");
        end if;
    end for;
    printf "Tensor coefficient test passed for 10 random tests.\n";
end procedure;

function MF_TensorContraction(Ten,N,contr_modes,contr_indices)
    /*
        Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given contr_modes and contr_indices two sequences of same length L, returns the contraction space of Ten obtained by contracting the modes contr_modes with the indices contr_indices corresponding.
        The output is an element of VectorSpace(F, nn1*...*nn(k-L)) where nn obtained by removing from N the entries in positions contr_modes. 
        The output Res is such that the coefficient of Res is the coefficient of Ten where we append contr_indices to the tuple of indices corresponding to the coefficient of Res.
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if #contr_modes ne #contr_indices then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "contr_modes and contr_indices must have the same length.");
    end if;
    if exists(j){ j : j in [1..#contr_modes] | contr_modes[j] lt 1 or contr_modes[j] gt #N } then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "All entries of contr_modes must be in the range [1..k] where N = [n1,...,nk].");
    end if;
    if exists(j){ j : j  in [1..#contr_indices] | contr_indices[j] lt 1 or contr_indices[j] gt N[contr_modes[j]] } then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "All entries of contr_indices must be in the range [1..nj] where N = [n1,...,nk] and contr_modes[j] = n. ");
    end if;
    if #contr_modes ne #Seqset(contr_modes) then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "contr_modes must not contain duplicates.");
    end if;
    if Degree(Parent(Ten)) ne &*N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "The degree of the ambient space of Ten must be n1*...*nk where N = [n1,...,nk].");
    end if;
    if #contr_modes gt #N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "The number of modes to contract must be less or equal to the length of N.");
    end if;
    if contr_modes ne Sort(contr_modes) then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContraction", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices> >, "contr_modes must be sorted in increasing order.");
    end if;

    if #contr_modes eq 0 then
        return Ten;
    end if;
    if #contr_modes eq #N then
        return MF_TensorCoefficient(Ten, N, contr_indices);
    end if;

    nn := [N[i] : i in [1..#N] | not i in contr_modes];
    Res := VectorSpace(BaseRing(Parent(Ten)), &*nn)!0;
    for i_int in [1..&*nn] do
        i := MF_IntToIntTuple(nn, i_int - 1);
        i_for_Ten := [];
        jnn := 1;
        jcontr := 1;
        for j in [1..#N] do
            if j in contr_modes then
                i_for_Ten[j] := contr_indices[jcontr];
                jcontr +:= 1;
            else
                i_for_Ten[j] := i[jnn];
                jnn +:= 1;
            end if;
        end for;
        Res[i_int] := MF_TensorCoefficient(Ten, N, i_for_Ten);
    end for;
    return Res;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorContraction(Ten,N,contr_modes,contr_indices)", "Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given contr_modes and contr_indices two sequences of same length L, returns the contraction space of Ten obtained by contracting the modes contr_modes with the indices contr_indices corresponding. The output is an element of VectorSpace(F, nn1*...*nn(k-L)) where nn obtained by removing from N the entries in positions contr_modes. The output Res is such that the coefficient of Res is the coefficient of Ten where we append contr_indices to the tuple of indices corresponding to the coefficient of Res.", "LINALG", "\tTen: tensor in VectorSpace(F,n1*...*nk),\n\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\tcontr_modes: sequence of integers,\n\tcontr_indices: sequence of integers.">
);
procedure MF_TestTensorContraction()
    for test in [1..100] do
        k := Random([3..5]);
        N := [Random([2..5]) : i in [1..k]];
        F := GF(2);
        //Take a random elementary tensor, contract it and check if we get the right other elementary tensor.
        i := [Random([1..N[j]]) : j in [1..k]];
        elem := MF_ElementaryTensor(N, F, i);
        nb_contr := Random([1..k-2]);
        contr_modes := Sort(Setseq(Random(Subsets({1..k}, nb_contr))));
        contr_indices := [Random([1..N[contr_modes[j]]]) : j in [1..nb_contr]];
        contr := MF_TensorContraction(elem, N, contr_modes, contr_indices);
        //So, contr should either be zero or an elementary tensor. It is zero if and only if the contraction has been done along a mode j where ij is not equal to the corresponding contr_index. Otherwise, contr should be the elementary tensor corresponding to the indices obtained from i by removing the entries in positions contr_modes and appending contr_indices at the end.
        if exists(j){ j : j in [1..#contr_modes] | i[contr_modes[j]] ne contr_indices[j] } then
            //supposed to get zero
            if contr ne Parent(contr)!0 then
                error MAGMAFUNCTIONS_FormatError("MF_TestTensorContraction", < <"N", N>, <"i", i>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices>, <"contr", contr> >, "Tensor contraction test failed: the contraction was supposed to be zero but it was not.");
            end if;
        else
            //supposed to be the elementary tensor corresponding to the indices obtained from i by removing the entries in positions contr_modes and appending contr_indices at the end.
            nn := [N[t] : t in [1..#N] | not t in contr_modes];
            i_expected := [];
            for j in [1..#N] do
                if j in contr_modes then
                    continue;
                else
                    Append(~i_expected, i[j]);
                end if;
            end for;
            elem_expected := MF_ElementaryTensor(nn, F, i_expected);
            if contr ne elem_expected then
                error MAGMAFUNCTIONS_FormatError("MF_TestTensorContraction", < <"N", N>, <"i", i>, <"contr_modes", contr_modes>, <"contr_indices", contr_indices>, <"contr", contr>, <"elem_expected", elem_expected> >, "Tensor contraction test failed: the contraction was supposed to be the elementary tensor corresponding to the indices obtained from i by removing the entries in positions contr_modes and appending contr_indices at the end, but it was not.");
            end if;
        end if;
    end for;
    printf "Tensor contraction test passed for 100 random tests.\n";
end procedure;

function MF_TensorContractionSpace(Ten,N,contr_modes)
    /*
        Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given contr_modes a sequence of integers, returns the contraction space of Ten obtained by contracting the modes contr_modes with all possible indices.
        The output is a vector subspace of VectorSpace(F, nn1*...*nn(k-L)) where nn obtained by removing from N the entries in positions contr_modes.
        The output is the span of all possible contractions along the modes contr_modes with all possible indices.
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if exists(j){ j : j in [1..#contr_modes] | contr_modes[j] lt 1 or contr_modes[j] gt #N } then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "All entries of contr_modes must be in the range [1..k] where N = [n1,...,nk].");
    end if;
    if #contr_modes ne #Seqset(contr_modes) then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "contr_modes must not contain duplicates.");
    end if;
    if Degree(Parent(Ten)) ne &*N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "The degree of the ambient space of Ten must be n1*...*nk where N = [n1,...,nk].");
    end if;
    if #contr_modes gt #N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "The number of modes to contract must be less than or equal to the length of N.");
    end if;
    if contr_modes ne Sort(contr_modes) then
        error MAGMAFUNCTIONS_FormatError("MF_TensorContractionSpace", < <"N", N>, <"Ten", Ten>, <"contr_modes", contr_modes> >, "contr_modes must be sorted in increasing order.");
    end if;

    if #contr_modes eq 0 then
        return sub<Parent(Ten) | Ten>;
    end if;
    if #contr_modes eq #N then
        F := Parent(Ten[1]);
        if Ten eq Parent(Ten)!0 then
            return sub<VectorSpace(F, 1) | {} >;
        else
            return sub<VectorSpace(F, 1) | VectorSpace(F, 1).1 >;
        end if;
    end if;

    nn := [N[i] : i in [1..#N] | not i in contr_modes];
    ContrSpace := VectorSpace(BaseRing(Parent(Ten)), &*nn);
    ContrSpaceGenFam := [];
    nn_contr := [N[i] : i in contr_modes];
    for i_int in [0..&*nn_contr -1] do
        contr_indices := MF_IntToIntTuple(nn_contr, i_int);
        Append(~ContrSpaceGenFam, MF_TensorContraction(Ten, N, contr_modes, contr_indices));
    end for;
    return sub<ContrSpace | ContrSpaceGenFam>;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorContractionSpace(Ten,N,contr_modes)", "Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given contr_modes a sequence of integers, returns the contraction space of Ten obtained by contracting the modes contr_modes with all possible indices. The output is a vector subspace of VectorSpace(F, nn1*...*nn(k-L)) where nn obtained by removing from N the entries in positions contr_modes. The output is the span of all possible contractions along the modes contr_modes with all possible indices.", "LINALG", "\tTen: tensor in VectorSpace(F,n1*...*nk),\n\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\tcontr_modes: sequence of integers.">
);

function MF_TensorSliceSpaceDimension(Ten,N,j)
    /*
        Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given j an integer in [1..k], returns the dimension of the slice space of Ten along the mode j, i.e. the vector subspace of VectorSpace(F, n1*...*n(j-1)*n(j+1)*...*nk) spanned by all possible slices of Ten along the mode j.
    */
    if #N eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_TensorSliceSpaceDimension", < <"N", N>, <"Ten", Ten>, <"j", j> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if Degree(Parent(Ten)) ne &*N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorSliceSpaceDimension", < <"N", N>, <"Ten", Ten>, <"j", j> >, "The degree of the ambient space of Ten must be n1*...*nk where N = [n1,...,nk].");
    end if;
    if j lt 1 or j gt #N then
        error MAGMAFUNCTIONS_FormatError("MF_TensorSliceSpaceDimension", < <"N", N>, <"Ten", Ten>, <"j", j> >, "j must be in the range [1..k] where N = [n1,...,nk].");
    end if;
    return Dimension(MF_TensorContractionSpace(Ten, N, [j]));
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorSliceSpaceDimension(Ten,N,j)", "Given Ten a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, and given j an integer in [1..k], returns the dimension of the slice space of Ten along the mode j, i.e. the vector subspace of VectorSpace(F, n1*...*n(j-1)*n(j+1)*...*nk) spanned by all possible slices of Ten along the mode j.", "LINALG", "\tTen: tensor in VectorSpace(F,n1*...*nk),\n\tN = [n1,...,nk]: non-empty sequence of positive integers,\n\tj: integer.">
);
procedure MF_TestTensorSliceSpaceDimension()
    for test in [1..100] do
        k := Random([1..5]);
        N := [Random([2..5]) : i in [1..k]];
        q := Random([2,3,4]);
        F := GF(q);
        T := <Random(VectorSpace(F, N[j])) : j in [1..k]>;
        Ten := MF_TensorProduct(T);
        if exists(j){ j : j in [1..k] | T[j] eq Parent(T[j])!0 } then
            if MF_TensorSliceSpaceDimension(Ten, N, j) ne 0 then
                error MAGMAFUNCTIONS_FormatError("MF_TestTensorSliceSpaceDimension", < <"N", N>, <"Ten", Ten>, <"j", j> >, "Tensor slice space dimension test failed: the dimension of the slice space along some mode was not 0 for a tensor with a zero slice along this mode.");
            end if;
        elif exists(j){ j : j in [1..k] | MF_TensorSliceSpaceDimension(Ten, N, j) ne 1} then
            error MAGMAFUNCTIONS_FormatError("MF_TestTensorSliceSpaceDimension", < <"N", N>, <"Ten", Ten> >, "Tensor slice space dimension test failed: the dimension of the slice space along some mode was not 1 for a rank-1 tensor.");
        end if;
    end for;
    printf "Tensor slice space dimension test passed for 100 random tests.\n";
end procedure;

function MF_TensorIsRankOne(x,N)
    /*
        Given x a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, returns true if x is of tensor rank 1, i.e. if it can be written as the tensor product of k vectors, and false otherwise.
        The function proceeds as follows:
          1. It find one non-zero entry in the tensor (if not returns false)
          2. It finds the k fibres crossing this entry.
          3. It checks if x is exacly the tensor product of these k fibres, if not returns false, if yes returns true.
    */
    
    Nprod := &*N;
    k := #N;

    //Step 1: find a non-zero entry in the tensor
    i_int := -1;
    for ii_int in [1..Nprod] do
        if x[ii_int] ne 0 then
            i_int := ii_int;
            break;
        end if;
    end for;
    if i_int eq -1 then
        return false;
    end if;
    cst := x[i_int];

    //Step 2: compute the k fibres crossing this entry
    i := MF_IntToIntTuple(N, i_int - 1);
    fibres := <MF_TensorContraction(x, N, [jj : jj in [1..k] | jj ne j], [i[jj] : jj in [1..k] | jj ne j]) : j in [1..k]>;
    
    //Step 3: check if x is exacly the tensor product of these k fibres
    for ii_int in [1..Nprod] do
        ii := MF_IntToIntTuple(N, ii_int - 1);
        entry := &*[fibres[j][ii[j]] : j in [1..k]] * cst^(1-k);
        if x[ii_int] ne entry then
            return false;
        end if;
    end for;
    return true;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_TensorIsRankOne(x,N)", "Given x a tensor in VectorSpace(F,n1*...*nk) for some field F, given N = [n1,...,nk] a sequence of positive integers, returns true if x is of tensor rank 1, i.e. if it can be written as the tensor product of k vectors, and false otherwise.", "LINALG", "\tx: tensor in VectorSpace(F,n1*...*nk),\n\tN = [n1,...,nk]: non-empty sequence of positive integers.">
);
procedure MF_TestTensorIsRankOne()
    /*
        Takes low enough parameters. Computes the segre variety. Firsts checks that all elements of the segre variety are rank 1. Then takes random tensors and checks that the function returns true if and only if the tensor is in the segre variety.
    */
    q := Random([2,3,4,5,7,8]);
    m := Random([2..10]);
    N := [Random([2..5]) : i in [1..m]];
    toolarge := true;
    while toolarge do
        if &*[q^N[j] -1 : j in [1..#N]]/(q-1)^(m-1) gt 10^5 then
            q := Random([2,3,4,5,7,8,9,11,13,16]);
            m := Random([2..10]);
            N := [Random([2..10]) : i in [1..m]];
        else
            toolarge := false;
        end if;
    end while;
    printf "Testing tensor rank 1 for N=%o and q=%o.\n", N, q;
    Segre := MF_Segre(N, q);
    printf "Testing all elements in the Segre variety...\n";
    if exists(s){ s : s in Segre | not MF_TensorIsRankOne(s, N) } then
        print "MF_TensorIsRankOne(\n%o\n)=false while tensor in Segre.\n", s;
        error MAGMAFUNCTIONS_FormatError("MF_TestTensorIsRankOne", < <"N", N>, <"q", q>, <"Segre", Segre> >, "Tensor rank 1 test failed: an element of the Segre variety was not of tensor rank 1.");
    end if;
    printf "Testing 1000 random tensors...\n";
    for tests in [1..1000] do
        x := Random(VectorSpace(GF(q), &*N));
        if MF_TensorIsRankOne(x, N) ne (x in Segre) then
            print "MF_TensorIsRankOne(\n%o\n) =!= (x in Segre).\n", x;
            error MAGMAFUNCTIONS_FormatError("MF_TestTensorIsRankOne", < <"N", N>, <"q", q>, <"x", x> >, "Tensor rank 1 test failed: the function returned a different result than the membership test in the Segre variety.");
        end if;
    end for;
    printf "Tensor rank 1 test passed for the Segrevariety and 1000 random tests.\n";
end procedure;


function MF_BestKnownMaxTensorRank(N, F : verbose := false)
    /*
        Given N = [n1,...,nk] a sequence of positive integers, given F a field or commutative ring, returns the best known lower and upper bounds for the maximum tensor rank of a tensor in F^N. Returns a sequence of the form [lower_bound, upper_bound].

        * * * * * * * * * * * * * * * * * * * 
        The function uses the following results for the exact values:
        
        [Howell 1978]
        If there exists a j such that N[j] >= Product(N)/N[j], then the maximum tensor rank is known and is Product(N)/N[j].

        [Brylinski 2002]
        For N = [2,2,2,2] and F = C, the maximum tensor rank is known and is 4.

        [Sumi Miyakazi Sakata 2009]
        For N = [n1,n2,2] with n1 >= n2 >= 2 and F a field of size at least n2, then the maximum tensor rank is known and is
            Min(  n2 + Floor(n1/2)  ,  2*n2  ).

        [Bremner Hu 2012 (unpublished)]
        For F = GF(2) the following maximum tensor ranks are known:
            N = [2,2,2]     -> 3
            N = [3,2,2]     -> 3
            N = [4,2,2]     -> 4
            N = [5,2,2]     -> 4
            N = [6,2,2]     -> 4
            N = [3,3,2]     -> 5
            N = [4,3,2]     -> 5
            N = [3,3,3]     -> 6
            N = [2,2,2,2]   -> 6
            N = [3,2,2,2]   -> 6

        [Bremner Stavrou 2013]
        For N = [2,2,2] the maximum tensor rank is known and is 3 for F = GF(2) and F = GF(3), 
        and for N = [2,2,2,2], the maximum tensor rank is 6 for F = GF(2) and 5 for F = GF(3). 

        [Bremner Hu 2013]
        For N = [3,3,3] and F = R or F = C, the maximum tensor rank is known and is 5.

        [Lavrauw Sheekey 2017]
        For N = [3,3,2] and F a field, the maximum tensor rank is known and is:
            5 if F = GF(2),
            4 else.

        [Stavrou Low 2021]
        For N = [2,...,2] of length m and F = GF(2), the maximum tensor rank is known and is:
            2 * 3^(m/2 - 1) if m is even,
            3^(Floor(m/2)) if m is odd.
        
        [Song Zheng Huang 2022]
        For N = [n1,n2,2] (with n1 >= n2 >= 2) and F a finite field, the tensor rank is known and is
            For q=2 :
                n2 + Ceiling(n1/2)   if  n1 <= 2*n2 - 2,
                2*n2 - 1             if  n1  = 2*n2 - 1,
                2*n2                 if  n1 >= 2*n2.
            For q > 2 :
                n2 + Floor(n1/2)     if n1 <= 2*n2 - 1,
                2*n2                 if n1 >= 2*n2. 

        [Yang 2025]
        For F = GF(2), the following maximum tensor ranks are known:
            N = [4,3,3]     -> 6
            N = [4,4,3]     -> 8
            N = [5,3,3]     -> 7

        [Yang 2026]
        For F = GF(2), the following maximum tensor ranks are known:
            N = [k,3,3]
                k=3,4       -> 6
                k=5         -> 7
                k=6,7,8     -> 8
            N = [k,4,3]
                k=4,5       -> 8
                k=6,7       -> 9
                k=8         -> 10 
                k=9,10,11   -> 11
            N = [k,4,4]
                k=4         -> 9
                k=13,14,15  -> 15




    
        * * * * * * * * * * * * * * * * * * * 
        and the following results for the lower and upper-bounds:

        [Inclusion lower bound]
        For N = [n1,...,nk], if M = [n1,...,n(j-1),nj - 1, n(j+1),...,nk], then the maximum tensor rank of a tensor in F^N is at least the (least) maximum tensor rank of a tensor in F^M.

        [Howell 1978 - Roth 1991]
        For N = [n,n,L] with n >= L, the maximum tensor rank is at most nL - Floor(L^2/4).

        [Howell 1978]
        With P = &*N and S = &+N, the maximum tensor rank is lower-bounded by the following values:
            If F = GF(q) :        P/(S - (m-1)*Log(q,q-1))
            If F infinite field : P/(S-m+1)
            If F com ring with 1: P/S

        [Kruskal 1977 + Gabidulin 1984]
        For N = [n1,n2,n3] with n1 >= n2 >= n3, for F a finite field, we know that for each d in [1..n3], 
        there exists an MRD code of minimum distance d and dimension n2*(n3-d+1) over F. The generator tensor
        of this code has tensor rank at least n2*(n3-d+1) + d - 1. Therefore, 
            n1 >= n2*(n3-d+1)  implies max.rank >= n2*(n3-d+1) + d - 1.

        [Kruskal 1977 + Roth 1996 + whoever generalised Kruskal's result to more than 3 factors before me]
        For N = [n1,...,nk] with n1 >= ... >= nk, for F a finite field, we know that for each d in [1..(k-2)(n2-1) +1],
        there exists a tensor code n2x...xn2 of minimum distance d and dimension n2^(k-1) - n2*Binom(d+k-4,k-2) over F. 
        NOTE THAT IT IS POSSIBLE TO IMPROVE A BIT THE DIMENSION HERE BY ACTUALY COMPUTING THE SIZE OF THE SET S OF ROTH.
        By puncturing, there exists a tensor code over F of size n2 x ... x nk of minimum distance d and dimension at least
            n2*...*nk - n2*Binom(d+k-4,k-3)
        Therefore, by Kruskal theorem, the generator tensor of this code has tensor rank at least 
            n2*...*nk - n2*Binom(d+k-4,k-3) + d - 1. 
        Thus we have 
            n1 >= n2*...*nk - n2*Binom(d+k-4,k-3)  implies max.rank >= n2*...*nk - n2*Binom(d+k-4,k-3) + d - 1.

        [Landsberg Teilter 2010]
        For F algebraicaly closed field of characteristic 0, the maximum tensor rank of a tensor in F^N is at most
            &*N - &+N + #N.

        [Alexeev Forbes Tsimerman 2011]
        For N = [n,n,n] with n >= 3 over any field F, if H(n) is the number of 1 in the binary expansion of n, 
        then there exists a tensor in F^N of tensor rank at least 3n - 2H(n) - Floor(Log(2,n-1)) -2.

        [Kong Jiang 2013]
        For N = [2,2,2,2] and F = R, the maximum tensor rank is at most 5.

        [Bremner Hu 2013]
        For N = [3,3,2] and F = R or F = C, the maximum tensor rank is at most 4.
    
        [Lavrauw Pavan Zanella 2013]
        For N = [3,3,3], the maximum tensor rank is at most 6.

        [Yang 2026]
        For F = GF(2) and N=[k,4,4] the we have the following lower bounds for the maximum tensor rank:
            N = [k,4,4]
                k=5       -> at least 9
                k=6       -> at least 10
                k=7       -> at least 11
                k=8,9     -> at least 12
                k=10,11   -> at least 13
                k=12      -> at least 14


        We get also the following bounds using the generic rank and [Blekherman-Teitler 2015] 
            Maximum rank <= 2* Generic rank
        on an algebraically closed field. By definition, the generic rank is the expected rank of the Segre variety when 
        the ambiant space is non-defective. The expected rank of the Segre variety is known to be
            Generic rank = Ceiling( &*N / (&+N - #N +1) )
        and we know that the space is non-defective in the following non-trivial cases:
            [Catalisano Geramita Gimigliano 2008]
            When N = [2,2,...,2,2] with #N >= 5, the Segre variety is non-defective.

            [Lickteig 1985]
            When N = [n,n,n] with n >= 4, the Segre variety is non-defective.

            [Gesmundo 2013]
            When N = [n,n,n,n] with n=3,4,5,6,7,8,10, the Segre variety is non-defective.

            [Abo Ottaviani Peterson 2008] 
            If N = [n1,...,nk] with n1 >= ... >= nk and n1 >= Product(n2,...,nk) - Sum(n2,...,nk) +3, then the Segre variety is non-defective.
            
            
        as well as Howell heavy recursion formula :
        [Howell 1978]
        For any pair j1<j2 in [1..m], with M = N - [0,...,1,0,...,1,0,...,0] at locations of j1 and j2, if T is the maximum tensor rank of a tensor in F^M, then the maximum tensor rank of a tensor in F^N is at most 
             T + &*N/(N[j1]*N[j2]).
    
    */
    m := #N;

    if m eq 0 then
        error MAGMAFUNCTIONS_FormatError("MF_BestKnownMaxTensorRank", < <"N", N>, <"F", F> >, "N must be a non-empty sequence of positive integers.");
    end if;
    if exists(j){ j : j in [1..m] | N[j] le 0 } then
        error MAGMAFUNCTIONS_FormatError("MF_BestKnownMaxTensorRank", < <"N", N>, <"F", F> >, "All entries of N must be positive integers.");
    end if;
    if not ISA(Type(F),Rng) then 
        error MAGMAFUNCTIONS_FormatError("MF_BestKnownMaxTensorRank", < <"N", N>, <"F", F> >, "F must be a field or a commutative ring.");
    end if;
    if not IsCommutative(F) then
        error MAGMAFUNCTIONS_FormatError("MF_BestKnownMaxTensorRank", < <"N", N>, <"F", F> >, "F must be a commutative ring.");
    end if;

    //Sort N in decreasing order
    if N ne Reverse(Sort(N)) then
        return MF_BestKnownMaxTensorRank(Reverse(Sort(N)), F : verbose := verbose);
    end if;

    //Remove all entries equal to 1 from N
    if exists(j){ j : j in [1..m] | N[j] eq 1 } then
        if forall(j){ j : j in [1..m] | N[j] eq 1 } then
            return [1, 1];
        else
            return MF_BestKnownMaxTensorRank([N[j] : j in [1..m] | N[j] ne 1], F : verbose := verbose);
        end if;
    end if;

    //========================
    //===== EXACT VALUES =====
    //========================

    //Vector case
    if #N eq 1 then
        if verbose then
            printf "Exact value: vector case.\n";
        end if;
        return [1, 1];
    end if;

    //Matrix case
    if #N eq 2 then
        if verbose then
            printf "Exact value: matrix case.\n";
        end if;
        return [Min(N), Min(N)];
    end if;

    //[Howell 1978]
    if N[1] ge &*[N[j] : j in [2..m]] then
        if verbose then
            printf "Exact value: [Howell 1978].\n";
        end if;
        return [&*[N[j] : j in [2..m]], &*[N[j] : j in [2..m]]];
    end if;

    //Case 2x2x2 field
    if N eq [2,2,2] and IsField(F) then
        if verbose then
            printf "Exact value: 2x2x2 field case.\n";
        end if;
        return [3, 3];
    end if;

    //[Brylinski 2002]
    if N eq [2,2,2,2] and Type(F) eq FldCom then
        if verbose then
            printf "Exact value: [Brylinski 2002].\n";
        end if;
        return [4, 4];
    end if;

    //[Sumi Miyakazi Sakata 2009]
    if #N eq 3 and N[3] eq 2 and IsField(F) and (not IsFinite(F) or #F ge N[2]) then
        if verbose then
            printf "Exact value: [Sumi Miyakazi Sakata 2009].\n";
        end if;
        return [Min(  N[2] + Floor(N[1]/2)  ,  2*N[2]  ), Min(  N[2] + Floor(N[1]/2)  ,  2*N[2]  )];
    end if;

    //[Bremner Hu 2013]
    if N eq [3,3,3] and (Type(F) eq FldRe or Type(F) eq FldCom) then
        if verbose then
            printf "Exact value: [Bremner Hu 2013].\n";
        end if;
        return [5, 5];
    end if;

    //[Bremner Stavrou 2013]
    if N eq [2,2,2] and (Type(F) eq FldFin and #F eq 3) then
        if verbose then
            printf "Exact value: [Bremner Stavrou 2013].\n";
        end if;
        return [3, 3];
    end if;
    if N eq [2,2,2,2] and (Type(F) eq FldFin and #F eq 3) then
        if verbose then
            printf "Exact value: [Bremner Stavrou 2013].\n";
        end if;
        return [5, 5];
    end if;

    //[Bremner Stavrou 2013]
    if Type(F) eq FldFin and #F eq 2 then
        val := [-1,-1];
        if N eq [2,2,2] then
            val := [3, 3];
        elif N eq [3,2,2] then
            val := [3, 3];
        elif N eq [4,2,2] then
            val := [4, 4];
        elif N eq [5,2,2] then
            val := [4, 4];
        elif N eq [6,2,2] then
            val := [4, 4];
        elif N eq [3,3,2] then
            val := [5, 5];
        elif N eq [4,3,2] then
            val := [5, 5];
        elif N eq [3,3,3] then
            val := [6, 6];
        elif N eq [2,2,2,2] then
            val := [6, 6];
        elif N eq [3,2,2,2] then
            val := [6, 6];
        end if;
        
        if val ne [-1,-1] then
            if verbose then
                printf "Exact value: [Bremner Stavrou 2013].\n";
            end if;
            return val;
        end if;
    end if;

    //[Stavrou Low 2021]
    if #N ge 3 and forall(j){ j : j in [1..m] | N[j] eq 2 } and Type(F) eq FldFin and #F eq 2 then
        if verbose then
            printf "Exact value: [Stavrou Low 2021].\n";
        end if;
        if IsEven(m) then
            return [2 * 3^(m div 2 - 1), 2 * 3^(m div 2 - 1)];
        else
            return [3^(Floor(m/2)), 3^(Floor(m/2))];
        end if;
    end if;
        
    //[Lavrauw Sheekey 2017]
    if N eq [3,3,2] then
        if verbose then
            printf "Exact value: [Lavrauw Sheekey 2017].\n";
        end if;
        if Type(F) eq FldFin and #F eq 2 then
            return [5, 5];
        else
            return [4, 4];
        end if;
    end if;

    //[Song Zheng Huang 2022]
    if #N eq 3 and N[3] eq 2 and Type(F) eq FldFin then
        if verbose then
            printf "Exact value: [Song Zheng Huang 2022].\n";
        end if;
        if #F eq 2 then
            if N[1] le 2*N[2] - 2 then
                val := N[2] + Ceiling(N[1]/2);
                return [val, val];
            elif N[1] eq 2*N[2] - 1 then
                val := 2*N[2] - 1;
                return [val, val];
            else
                val := 2*N[2];
                return [val, val];
            end if;
        else
            if N[1] le 2*N[2] - 1 then
                val := N[2] + Floor(N[1]/2);
                return [val, val];
            else
                val := 2*N[2];
                return [val, val];
            end if;
        end if;
    end if;

    //[Yang 2025]
    if Type(F) eq FldFin and #F eq 2 then
        val := [-1,-1];
        if N eq [4,3,3] then
            val := [6, 6];
        elif N eq [4,4,3] then
            val := [8, 8];
        elif N eq [5,3,3] then
            val := [7, 7];
        end if;
        if val ne [-1,-1] then
            if verbose then
                printf "Exact value: [Yang 2025].\n";
            end if;
            return val;
        end if;
    end if;

    //[Yang 2026]
    if Type(F) eq FldFin and #F eq 2 and #N eq 3 then
        if N[2] eq 3 and N[3] eq 3 then
            if verbose then
                printf "Exact value: [Yang 2026].\n";
            end if;
            if N[1] in {3,4} then
                return [6, 6];
            elif N[1] eq 5 then
                return [7, 7];
            elif N[1] in {6,7,8} then
                return [8, 8];
            end if;

        elif N[2] eq 4 and N[3] eq 3 then
            if verbose then
                printf "Exact value: [Yang 2026].\n";
            end if;
            if N[1] in {4,5} then
                return [8, 8];
            elif N[1] in {6,7} then
                return [9, 9];
            elif N[1] eq 8 then
                return [10, 10];
            elif N[1] in {9,10,11} then
                return [11, 11];
            end if;

        elif N[2] eq 4 and N[3] eq 4 then
            if verbose and N[1] in {4,13,14,15} then
                printf "Exact value: [Yang 2026].\n";
            end if;
            if N[1] eq 4 then
                return [9, 9];
            elif N[1] in {13,14,15} then
                return [15, 15];
            end if;

        end if;
    end if;


    //====================
    //====== BOUNDS ======
    //====================
    //In particular, we have here m >= 3.

    UBNames := [];
    LBNames := [];
    UBValues := [];
    LBValues := [];

    //Trivial bounds [Howell 1978]
    Append(~UBNames, "Trivial");
    Append(~LBNames, "Trivial");
    Append(~UBValues, &*[N[j] : j in [2..m]]);
    Append(~LBValues, Max(N));


    //[Howell 1978 - Roth 1991]
    if #N eq 3 and N[1] eq N[2] and N[1] ge N[3] then
        Append(~UBNames, "Howell-Roth nxnxL");
        Append(~UBValues, N[1]*N[3] - Floor(N[3]^2/4));
    end if;

    //[Howell 1978]
    Nprod := &*N;
    Nsum := &+N;
    if Type(F) eq FldFin then
        Append(~LBNames, "Howell lower bound (finite field)");
        Append(~LBValues, Ceiling(Nprod/(Nsum - (m-1)*Log(#F, #F-1))));
    elif IsField(F) then
        Append(~LBNames, "Howell lower bound (infinite field)");
        Append(~LBValues, Ceiling(Nprod/(Nsum - m + 1)));
    else
        Append(~LBNames, "Howell lower bound (commutative ring)");
        Append(~LBValues, Ceiling(Nprod/Nsum));
    end if;

    //[Kruskal 1977 + Gabidulin 1984]
    if #N eq 3 and IsField(F) and IsFinite(F) then
        if exists{d : d in [1..N[3]] | N[1] ge N[2]*(N[3]-d+1)} then
            d := Min({d : d in [1..N[3]] | N[1] ge N[2]*(N[3]-d+1)});
            Append(~LBNames, Sprintf("Kruskal-Gabidulin MRD generator d=%o", d));
            Append(~LBValues, N[2]*(N[3]-d+1) + d - 1);
        end if;
    end if;

    //[Kruskal 1977 + Roth 1996 + ??? (don't wanna take the credit for this one)]
    if #N gt 3 and IsField(F) and IsFinite(F) then
        d_ub := (m-2)*(N[2]-1) + 1;
        if exists{d : d in [1..d_ub] | N[1] ge &*N[2..m] - N[2]*Binomial(d+m-4,m-3)} then
            d := Min({d : d in [1..d_ub] | N[1] ge &*N[2..m] - N[2]*Binomial(d+m-4,m-3)});
            Append(~LBNames, Sprintf("Kruskal-Roth code generator d=%o", d));
            Append(~LBValues, &*N[2..m] - N[2]*Binomial(d+m-4,m-3) + d - 1);
        end if;
    end if;

    //[Landsberg Teilter 2010]
    if IsField(F) and Characteristic(F) eq 0 then
        if Type(F) eq FldCom or Type(F) eq FldAC then
            Append(~UBNames, "Landsberg-Teilter 2010");
            Append(~UBValues, &*N - &+N + #N);
        end if;
    end if;

    //[Alexeev Forbes Tsimerman 2011]
    if #N eq 3 and N[1] eq N[2] and N[1] eq N[3] and IsField(F) then
        n_binary := MF_IntToqary(N[1],2,Ceiling(Log(2,N[1]))+1);
        Hn := &+n_binary;
        Append(~LBNames, "Alexeev-Forbes-Tsimerman construction 2011");
        Append(~LBValues, 3*N[1] - 2*Hn - Ceiling(Log(2,N[1]-1)) - 2);
    end if;

    //[Kong Jiang 2013]
    if N eq [2,2,2,2] and Type(F) eq FldRe then
        Append(~UBNames, "Kong-Jiang 2x2x2x2");
        Append(~UBValues, 5);
    end if;
    
    //[Bremner Hu 2013]
    if N eq [3,3,2] and (Type(F) eq FldRe or Type(F) eq FldCom) then
        Append(~UBNames, "Bremne-Hu 3x3x2");
        Append(~UBValues, 4);
    end if;

    //[Lavrauw Pavan Zanella 2013]
    if N eq [3,3,3] and IsField(F) then
        Append(~UBNames, "Lavrauw-Pavan-Zanella 3x3x3");
        Append(~UBValues, 6);
    end if;

    //[Yang 2026]
    if Type(F) eq FldFin and #F eq 2 and #N eq 3 and N[2] eq 4 and N[3] eq 4 then
        Append(~LBNames, "Yang 2026 lower bound");
        if N[1] eq 5 then
            Append(~LBValues, 9);
        elif N[1] eq 6 then
            Append(~LBValues, 10);
        elif N[1] eq 7 then
            Append(~LBValues, 11);
        elif N[1] in {8,9} then
            Append(~LBValues, 12);
        elif N[1] in {10,11} then
            Append(~LBValues, 13);
        elif N[1] eq 12 then
            Append(~LBValues, 14);
        end if;
    end if;


    //Generic rank bounds [Blekherman-Teitler 2015]
    if IsField(F) and Characteristic(F) eq 0 then
        if Type(F) eq FldCom or Type(F) eq FldAC then
            ExpRank := Ceiling(&*N / (&+N - #N + 1));

            //[Catalisano Geramita Gimigliano 2008]
            if #N ge 5 and forall{j : j in [1..#N] | N[j] eq 2} then
                Append(~UBNames, "Generic rank upper bound 2x...x2");
                Append(~UBValues, 2*ExpRank);
            end if;

            //[Lickteig 1985]
            if #N eq 3 and N[1] eq N[2] and N[1] eq N[3] and N[1] ge 4 then
                Append(~UBNames, "Generic rank upper bound nxnxn");
                Append(~UBValues, 2*ExpRank);
            end if;

            //[Gesmundo 2013]
            if #N eq 4 and N[1] eq N[2] and N[1] eq N[3] and N[1] eq N[4] and N[1] in {3,4,5,6,7,8,10} then
                Append(~UBNames, "Generic rank upper bound nxnxnxn");
                Append(~UBValues, 2*ExpRank);
            end if;

            //[Abo Ottaviani Peterson 2008]
            if N[1] ge &*N[2..#N] - &+N[2..#N] + 3 then
                Append(~UBNames, "Generic rank upper bound unbalanced");
                Append(~UBValues, 2*ExpRank);
            end if;
        end if;
    end if;

    //=================
    //[Howell 1978] heavy recursion formula
    //=================


    //Step 1: save computation time by finding the different values in N
    DiffIdxN := {{j : j in [1..m] | N[j] eq nval} : nval in [2..Max(N)]};
    DiffIdxN := DiffIdxN diff {{}};
    //Step 2: compute the upper bound using pairs of indicies with same value in N
    BestRecursionUB := &*N;
    BestRecursionUBName := "";
    for idx in {idxx : idxx in DiffIdxN | #idxx ge 2} do
        J := Setseq(RandomSubset(idx, 2));
        M := N;
        M[J[1]] -:= 1;
        M[J[2]] -:= 1;
        T := MF_BestKnownMaxTensorRank(M, F : verbose := false);
        UB := T[2] + &*N/(N[J[1]]*N[J[2]]);
        if UB lt BestRecursionUB then
            BestRecursionUB := UB;
            BestRecursionUBName := Sprintf("Howell ub-recursion from %o (=%o)",M,T[2]);
        end if;
    end for;
    //Step 3: compute the upper bound using pairs of indicies with different values in N
    for SS in Subsets(DiffIdxN, 2) do
        SSS := Setseq(SS);
        j1 := Random(SSS[1]);
        j2 := Random(SSS[2]);
        M := N;
        M[j1] -:= 1;
        M[j2] -:= 1;
        T := MF_BestKnownMaxTensorRank(M, F : verbose := false);
        UB := T[2] + &*N/(N[j1]*N[j2]);
        if UB lt BestRecursionUB then
            BestRecursionUB := UB;
            BestRecursionUBName := Sprintf("Howell ub-recursion from %o (=%o)",M,T[2]);
        end if;
    end for;


    Append(~UBNames, BestRecursionUBName);
    Append(~UBValues, BestRecursionUB);


    //Inclusion lower bound
    BestInclusionLB := -1;
    BestInclusionLBName := "";
    for Idx in DiffIdxN do
        j := Random(Idx);
        M := N;
        M[j] -:= 1;
        T := MF_BestKnownMaxTensorRank(M, F : verbose := false);
        if T[1] gt BestInclusionLB then
            BestInclusionLB := T[1];
            BestInclusionLBName := Sprintf("Inclusion lb from %o (=%o)",M,T[1]);
        end if;
    end for;
    Append(~LBNames, BestInclusionLBName);
    Append(~LBValues, BestInclusionLB);

    //===== END : RETURN THE BOUNDS =====
    BestLB := Max(LBValues);
    BestUB := Min(UBValues);
    if verbose then
        IndxLb := { i : i in [1..#LBValues] | LBValues[i] eq BestLB };
        IndxUb := { i : i in [1..#UBValues] | UBValues[i] eq BestUB };
        printf "For F=%o and N=%o:\n", F, N;
        printf "  Best known lower bound: %o.\n", BestLB;
        for i in IndxLb do
            printf "    %o.\n", LBNames[i];
        end for;
        printf "  Best known upper bound: %o.\n", BestUB;
        for i in IndxUb do
            printf "    %o.\n", UBNames[i];
        end for;
    end if;

    return [BestLB, BestUB];
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_BestKnownMaxTensorRank(N,F:verbose:=false)", "Returns the best known lower and upper bounds for the maximum tensor rank of a tensor in F^N.", "TENSOR", "\tN: sequence of positive integers,\n\tF: field or commutative ring,\n\tverbose: boolean (default false).">
);


function MF_AutomorphismGroup(q,N)
    /*
        Given q a prime power, and given N = [N1,...,Nm] a sequence of nonnegative integers, returns the group 
        of tensor-rank preserving automorphisms of the tensor space Fq^(N1 otimes ... otimes Nm), that is the group
             GL(N1,Fq) x ... x GL(Nm,Fq) semidirect product with the symmetric group SN
        where SN is the subgroup of Sm that permutes the indices i,j in {1,...,m} such that Ni = Nj.
    */

    AmbVecGrp := GL(&*N, GF(q));
    Ambs := <VectorSpace(GF(q), N[i]) : i in [1..#N]>;

    //Generators of GL(N[j], GF(q)) for each j
    GLntuples := { <s> : s in Set(Generators(GL(N[1], GF(q))) join {IdentityMatrix(GF(q), N[1])})};
    for j in [2..#N] do
        GLnj := Set(Generators(GL(N[j], GF(q))) join {IdentityMatrix(GF(q), N[j])});
        GLntuples := { tup cat <s> : tup in GLntuples, s in GLnj};
    end for;

    GLnSnGens := [MF_KroneckerProduct(tup) : tup in GLntuples];


    //Generators of the symmetry group
    NVal := Set(N);
    for val in NVal do
        J := [j : j in [1..#N] | N[j] eq val];
        //We add in the generators of the automorphism group the permutation of the indices in J
        if #J gt 1 then
            for j_idx in [2..#J] do
                j1 := J[1];
                jj := J[j_idx];
                //Construction of the permutation matrix (j1 jj)
                P := ZeroMatrix(GF(q), &*N, &*N);
                //Index i=(i1,...,in) is mapped to i'=(i1,...,ijj,...,ij1,...,in)
                for i_idx in [1..&*N] do
                    i := MF_IntToIntTuple(N,i_idx-1);
                    ii := i;
                    tamp := ii[j1];
                    ii[j1] := ii[jj];
                    ii[jj] := tamp;
                    ii_idx := MF_IntTupleToInt(N,ii)+1;
                    //Elem(i_idx) |-> Elem(ii_idx); 
                    P[ii_idx][i_idx] := 1;
                end for;
                Append(~GLnSnGens, P);
            end for;
        end if;
    end for;

    GLnSn := sub<GL(&*N, GF(q)) | GLnSnGens>;
    return GLnSn;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_AutomorphismGroup(q,N)", "Given q a prime power, and given N = [N1,...,Nm] a sequence of nonnegative integers, returns the group of tensor-rank preserving automorphisms of the tensor space Fq^(N1 otimes ... otimes Nm), that is the group GL(N1,Fq) x ... x GL(Nm,Fq) semidirect product with the symmetric group SN where SN is the subgroup of Sm that permutes the indices i,j in {1,...,m} such that Ni = Nj.", "CMBTRCS", "\tq: prime power,\n\tN = [N1,...,Nm]: sequence of nonnegative integers.">
);




//=============================================================
//          DISPLAY, WRITE, STRING HANDLING
//=============================================================
function MF_RealToString(x)
    /*
        Converts a real number to a string with 30 digits after the comma.
    */
    Ent := IntegerToString(Floor(x));
    NbDigInt := #Ent;
    Str := IntegerToString(Floor(x * 10^30));
    if Floor(x) eq 0 then
        mm := 1;
    else
        mm := NbDigInt + 1;
    end if;
    Str := Ent cat "." cat Substring(Str, mm, 30 - NbDigInt);
    return Str;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_RealToString(x)", "Converts a real number to a string with 30 digits after the comma.", "DISP", "\tx: real number.">
);

function MF_IntMatrixToCSV(M)
    L := Nrows(M);
    C := Ncols(M);
    if L * C eq 0 then
        return "";
    end if;
    Str := "";
    for i in [1..(L - 1)] do
        for j in [1..(C - 1)] do
            Str := Str cat IntegerToString(M[i, j]) cat ",";
        end for;
        Str := Str cat IntegerToString(M[i, C]) cat "\n";
    end for;
    for j in [1..(C - 1)] do
        Str := Str cat IntegerToString(M[L, j]) cat ",";
    end for;
    Str := Str cat IntegerToString(M[L, C]);
    return Str;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_IntMatrixToCSV(M)", "Converts an integer matrix to a CSV string.", "DISP", "\tM: integer matrix.">
);

function MF_FieldToString(x, Q)
    Field := Parent(x);
    if x in PrimeField(Field) then
        for k in [0..(#PrimeField(Field) - 1)] do
            if x eq Field!k then
                return "GF(" cat IntegerToString(Q) cat ")!" cat IntegerToString(k);
            end if;
        end for;
    else
        for m in [0..(Q - 1)] do
            if x eq Field.1^m then
                return "GF(" cat IntegerToString(Q) cat ").1^" cat IntegerToString(m);
            end if;
        end for;
    end if;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_FieldToString(x,Q)", "Converts an element x of GF(Q) to a string of the form GF(Q)!k if x is in the prime field, or GF(Q).1^m if x is a power m of the generator of the field.", "DISP", "\tx: element of GF(Q),\n\tQ: prime power.">
);

function MF_AUX_FieldToStringSeq(x, Q)
    Field := Parent(x);
    if x in PrimeField(Field) then
        for k in [0..(#PrimeField(Field) - 1)] do
            if x eq Field!k then
                return IntegerToString(k);
            end if;
        end for;
    else
        for m in [0..(Q - 1)] do
            if x eq Field.1^m then
                return "GF(" cat IntegerToString(Q) cat ").1^" cat IntegerToString(m);
            end if;
        end for;
    end if;
end function;
function MF_SequenceFieldToString(Seq, Q)
    ElemAsString := &cat [MF_AUX_FieldToStringSeq(s, Q) cat "," : s in Seq];
    return "[GF(" cat IntegerToString(Q) cat ")! " cat Substring(ElemAsString, 1, #ElemAsString - 1) cat "]";
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_SequenceFieldToString(Seq,Q)", "Converts a sequence Seq of elements of GF(Q) to a string of the form [GF(Q)! k1, GF(Q)! k2, ...] where each ki is either an integer if the element is in the prime field, or a string of the form GF(Q).1^m if the element is a power m of the generator of the field.", "DISP", "\tSeq: sequence of elements of GF(Q),\n\tQ: prime power.">
);

function MF_MatrixFieldToString(M, Q)
    nr := Nrows(M);
    nc := Ncols(M);
    SeqM := &cat [[M[i, j] : j in [1..nc]] : i in [1..nr]];
    return "Matrix(" cat IntegerToString(nr) cat "," cat IntegerToString(nc) cat "," cat MF_SequenceFieldToString(SeqM, Q) cat ")";
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_MatrixFieldToString(M,Q)", "Converts a matrix M with entries in GF(Q) to a string of the form Matrix(nr,nc,[GF(Q)! k1, GF(Q)! k2, ...]) where nr and nc are the number of rows and columns of M, and each ki is either an integer if the entry is in the prime field, or a string of the form GF(Q).1^m if the entry is a power m of the generator of the field.", "DISP", "\tM: matrix with entries in GF(Q),\n\tQ: prime power.">
);


function MF_RealMatrixToCSV(M)
    L := Nrows(M);
    C := Ncols(M);
    if L * C eq 0 then
        return "";
    end if;
    Str := "";
    for i in [1..(L - 1)] do
        for j in [1..(C - 1)] do
            Str := Str cat RealToString(M[i, j]) cat ",";
        end for;
        Str := Str cat RealToString(M[i, C]) cat "\n";
    end for;
    for j in [1..(C - 1)] do
        Str := Str cat RealToString(M[L, j]) cat ",";
    end for;
    Str := Str cat RealToString(M[L, C]);
    return Str;
end function;
MAGMAFUNCTIONS_registery := MAGMAFUNCTIONS_add(
    MAGMAFUNCTIONS_registery,
    <"MF_RealMatrixToCSV(M)", "Converts a real matrix to a CSV string with 30 digits after the comma for each entry.", "DISP", "\tM: real matrix.">
);






//===========================================================
//          MATHFUNCTIONS DESCRIPTION
//===========================================================
procedure MAGMAFUNCTIONS_help()
    printf "\n==========================\n";
    nb := 1;
    for type in Set(MAGMAFUNCTIONS_registery[3]) do
        for i in [1..#MAGMAFUNCTIONS_registery[1]] do
            if MAGMAFUNCTIONS_registery[3][i] eq type then
                printf " %2o %o\t%o\n", nb, MAGMAFUNCTIONS_registery[3][i], MAGMAFUNCTIONS_registery[1][i];
                nb +:= 1;
            end if;
        end for;
    end for;
    printf "\nUse MAGMAFUNCTIONS_info(x) for more details on a specific function, where x is either the function number or the function name. Use MAGMAFUNCTIONS_help_type(type) for more details on all functions of a specific type, where type is either ARITH, CMBTRCS, BIJCTNS, TEST.\n\n";
end procedure;
procedure MAGMAFUNCTIONS_info(x)
    if Type(x) eq RngIntElt then
        // If the input is an integer, its x-th function when ordered by type.
        nb := 1;
        for type in Set(MAGMAFUNCTIONS_registery[3]) do
            for i in [1..#MAGMAFUNCTIONS_registery[1]] do
                if MAGMAFUNCTIONS_registery[3][i] eq type then
                    if nb eq x then
                        printf "\n";
                        printf "[%o] %o\n%o\n%o\n\n",
                            MAGMAFUNCTIONS_registery[3][i],
                            MAGMAFUNCTIONS_registery[1][i],
                            MAGMAFUNCTIONS_registery[4][i],
                            MAGMAFUNCTIONS_registery[2][i];
                        return;
                    end if;
                    nb +:= 1;
                end if;
            end for;
        end for;
        error MAGMAFUNCTIONS_FormatError("MAGMAFUNCTIONS_info", < <"x", x> >, "No function number was found in MAGMAFUNCTIONS.");
    elif Type(x) eq MonStgElt then
        // If the input is a string, the function with that name.
        for i in [1..#MAGMAFUNCTIONS_registery[1]] do
            if MAGMAFUNCTIONS_registery[1][i] eq x then
                printf "\n";
                printf "[%o] %o\n%o\n%o\n\n",
                    MAGMAFUNCTIONS_registery[3][i],
                    MAGMAFUNCTIONS_registery[1][i],
                    MAGMAFUNCTIONS_registery[4][i],
                    MAGMAFUNCTIONS_registery[2][i];
                return;
            end if;
        end for;
        error MAGMAFUNCTIONS_FormatError("MAGMAFUNCTIONS_info", < <"x", x> >, "No function named was found in MAGMAFUNCTIONS.");
    else
        error MAGMAFUNCTIONS_FormatError("MAGMAFUNCTIONS_info", < <"x", x> >, "Input must be either an integer or a string.");
    end if;
end procedure;
procedure MAGMAFUNCTIONS_help_type(thetype)
    printf "\n==========================\n";
    nb := 1;
    for type in Set(MAGMAFUNCTIONS_registery[3]) do
        for i in [1..#MAGMAFUNCTIONS_registery[1]] do
            if MAGMAFUNCTIONS_registery[3][i] eq type then
                if type eq thetype then
                    printf " %2o %o\t%o\n", nb, MAGMAFUNCTIONS_registery[3][i], MAGMAFUNCTIONS_registery[1][i];
                end if;
                nb +:= 1;
            end if;
        end for;
    end for;
    printf "\nUse MAGMAFUNCTIONS_info(x) for more details on a specific function, where x is either the function number or the function name. Use MAGMAFUNCTIONS_help_type(type) for more details on all functions of a specific type, where type is either ARITH, CMBTRCS, BIJCTNS, TEST.\n\n";
end procedure;
procedure MAGMAFUNCTIONS_all_info()
    for i in [1..#MAGMAFUNCTIONS_registery[1]] do
        MAGMAFUNCTIONS_info(i);
    end for;

end procedure;
