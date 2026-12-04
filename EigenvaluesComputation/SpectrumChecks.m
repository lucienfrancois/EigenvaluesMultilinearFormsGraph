/*
    This code has for purpose to check the correctness of the computed spectrum of the multilinear forms graph.
    The data is stored in DATASET_SUMMARY_KnownSpectra.csv, DATASET_EIGENVALUES_KnownSpectra.csv and DATASET_MULTIPLICITIES_KnownSpectra.csv.
    The computation is based on the article "The multilinear forms graph and the eigenvalue method for tensor codes." by Eimear Byrne and Lucien Francois. 
*/

FILE_SUMMARY := Open("DATASET_SUMMARY_KnownSpectra.csv", "r");
str_summ := Read(FILE_SUMMARY);
lines_summ := Split(str_summ, "\n");
tab_summ := [ Split(lines_summ[i], ",") : i in [1..#lines_summ] ];
SUMMARY := [ [StringToInteger(tab_summ[i][j]) : j in [1..#tab_summ[i]]] : i in [1..#tab_summ] ];

FILE_EIGENVALUES := Open("DATASET_EIGENVALUES_KnownSpectra.csv", "r");
str_eig := Read(FILE_EIGENVALUES);
lines_eig := Split(str_eig, "\n");
tab_eig := [ Split(lines_eig[i], ",") : i in [1..#lines_eig] ];
EIGENVALUES := [ [StringToInteger(tab_eig[i][j]) : j in [1..#tab_eig[i]]] : i in [1..#tab_eig] ];

FILE_MULTIPLICITIES := Open("DATASET_MULTIPLICITIES_KnownSpectra.csv", "r");
str_mult := Read(FILE_MULTIPLICITIES);
lines_mult := Split(str_mult, "\n");
tab_mult := [ Split(lines_mult[i], ",") : i in [1..#lines_mult] ];
MULTIPLICITIES := [ [StringToInteger(tab_mult[i][j]) : j in [1..#tab_mult[i]]] : i in [1..#lines_mult] ];


//===================================================
//== CHECK 0: COMPATIBILITY OF THE DATASETS
//===================================================
if #SUMMARY ne #EIGENVALUES or #SUMMARY ne #MULTIPLICITIES then
    error "The three datasets do not have the same number of entries.";
end if;

//===================================================
//== CHECK 1: THE KNOWN EIGENVALUES AND THEIR MULTIPLICITIES
//===================================================

// |S_N| must have multiplicity 1.
// |S_N| - q^(&+N - #N +1) must have multiplicity |S_N|, with S_N the Segre.
// The least eigenvalue must be -|S_N(j)|/(q-1), whith N(j) beeing the tuple N with the biggest entry N[j] removed (once). Its multiplicity is not known in general.

for nb in [1..#SUMMARY] do
    q := SUMMARY[nb][1];
    N := SUMMARY[nb][2..#SUMMARY[nb]];
    m := #N;
    SN := Floor(&* [ (q^N[i]-1) : i in [1..m] ]/(q-1)^(m-1));
    if EIGENVALUES[nb][1] ne SN then
        printf "[%o] The first eigenvalue for q=%o, N=%o is %o.\n", nb, q, N, EIGENVALUES[nb][1];
        error "The first eigenvalue must be |S_N|.";
    end if;
    if MULTIPLICITIES[nb][1] ne 1 then
        printf "[%o] The multiplicity of the first eigenvalue for q=%o, N=%o is %o.\n", nb, q, N, MULTIPLICITIES[nb][1];
        error "The multiplicity of the first eigenvalue must be one.";
    end if;
    EV1 := SN - q^(&+N - m + 1);
    if EIGENVALUES[nb][2] ne EV1 then
        printf "[%o] The second eigenvalue for q=%o, N=%o is %o.\n", nb, q, N, EIGENVALUES[nb][2];
        error "The second eigenvalue must be |S_N| - q^(&+N - #N +1).";
    end if;
    if MULTIPLICITIES[nb][2] ne SN then
        printf "[%o] The multiplicity of the second eigenvalue for q=%o, N=%o is %o.\n", nb, q, N, MULTIPLICITIES[nb][2];
        error "The multiplicity of the second eigenvalue must be |S_N|.";
    end if;
    j := Index(N, Max(N));
    Nj := Remove(N, j);
    SNj := &* [ (q^Nj[i]-1) : i in [1..m-1] ]/(q-1)^(m-2);
    EVmin := -SNj/(q-1);
    if EIGENVALUES[nb][#EIGENVALUES[nb]] ne EVmin then
        printf "[%o] The least eigenvalue for q=%o, N=%o is %o.\n", nb, q, N, EIGENVALUES[nb][#EIGENVALUES[nb]];
        error "The least eigenvalue must be -|S_N(j)|/(q-1).";
    end if;
end for;


//===================================================
//== CHECK 2: SUMS
//===================================================

// The sum of the eigenvalues counted with multiplicities must be zero, since the graph has no loops.
// The sum of the multiplicities must be q^(&*N), since this is the number of vertices of the graph.
// The sum of the squares of the eigenvalues counted with multiplicities must be equal to twice the number of edges of the graph.
// The sum of the cubes of the eigenvalues counted with multiplicities must be equal to six times the number of triangles of the graph. 


for nb in [1..#SUMMARY] do
    q := SUMMARY[nb][1];
    N := SUMMARY[nb][2..#SUMMARY[nb]];
    m := #N;
    SN := Floor(&* [ (q^N[i]-1) : i in [1..m] ]/(q-1)^(m-1));
    
    r := #EIGENVALUES[nb];
    sumEV := &+ [ EIGENVALUES[nb][i]*MULTIPLICITIES[nb][i] : i in [1..r] ];
    if sumEV ne 0 then
        printf "[%o] The sum of the eigenvalues for q=%o, N=%o is %o.\n", nb, q, N, sumEV;
        error "The sum of the eigenvalues counted with multiplicities must be zero.";
    end if;

    sumMult := &+ [ MULTIPLICITIES[nb][i] : i in [1..r] ];
    if sumMult ne q^(&*N) then
        printf "[%o] The sum of the multiplicities for q=%o, N=%o is %o.\n", nb, q, N, sumMult;
        error "The sum of the multiplicities must be q^(&*N).";
    end if;

    sumEV2 := &+ [ EIGENVALUES[nb][i]^2*MULTIPLICITIES[nb][i] : i in [1..r] ];
    if sumEV2 ne Floor(q^(&*N)*SN) then
        printf "[%o] The sum of the squares of the eigenvalues for q=%o, N=%o is %o.\n", nb, q, N, sumEV2;
        error "The sum of the squares of the eigenvalues counted with multiplicities must be equal to the number of edges of the graph.";
    end if;

    sumEV3 := &+ [ EIGENVALUES[nb][i]^3*MULTIPLICITIES[nb][i] : i in [1..r] ];
    trigs := q^(&*N) * SN * (&+[q^N[i] : i in [1..m]] - (m-1)*q -2); 
    if sumEV3 ne trigs then
        printf "[%o] The sum of the cubes of the eigenvalues for q=%o, N=%o is %o.\n", nb, q, N, sumEV3;
        error "The sum of the cubes of the eigenvalues counted with multiplicities must be equal to six times the number of triangles of the graph.";
    end if;
end for;


//===================================================
//== CHECK 3: ALGEBRAIC FORM OF EIGENVALUES
//===================================================

//With j beeing an entry of N with Nj = Max(N), every eigenvalues should be between -|SNj|(q-1) and |SN|. 
//If lambda is an eigenvalue, then lambda - |SN| must be a multiple of q^(Nj).

for nb in [1..#SUMMARY] do
    q := SUMMARY[nb][1];
    N := SUMMARY[nb][2..#SUMMARY[nb]];
    m := #N;
    SN := Floor(&* [ (q^N[i]-1) : i in [1..m] ]/(q-1)^(m-1));
    j := Index(N, Max(N));
    Nj := Remove(N, j);
    SNj := &* [ (q^Nj[i]-1) : i in [1..m-1] ]/(q-1)^(m-2);

    for i in [1..#EIGENVALUES[nb]] do
        lambda := EIGENVALUES[nb][i];
        if lambda lt -SNj/(q-1) or lambda gt SN then
            printf "[%o] The eigenvalue %o for q=%o, N=%o is not in the interval [-|S_N(j)|/(q-1), |S_N|].\n", nb, lambda, q, N;
            error "The eigenvalue is not in the expected interval.";
        end if;
        if (lambda - SN) mod q^N[j] ne 0 then
            printf "[%o] The eigenvalue %o for q=%o, N=%o is not of the form |S_N| + k*q^(N[j]).\n", nb, lambda, q, N;
            error "The eigenvalue is not of the expected form.";
        end if;
    end for;
end for;
