function SymplecticToAdditiveCode(C)
    Fq := BaseRing(C);
    q := #Fq;
    n_full := Length(C);
    n_half := n_full div 2;
    Fq2<w> := GF(q^2);
    G := BasisMatrix(C);
    rows := [];
    for i in [1..Nrows(G)] do
        row := [ Fq2!(G[i, j]) + w * Fq2!(G[i, n_half + j]) : j in [1..n_half] ];
        Append(~rows, row);
    end for;
    return AdditiveCode(Fq, Matrix(Fq2, rows)); 
end function;

F3 := GF(3);
N := 46;
K := 32;

print "--------------------------------------------------------";
printf "1. Generating random [%o, %o] classical code over GF(3)...\n", N, K;
C_classical := RandomLinearCode(F3, N, K);

print "2. Converting to Additive Code C_add...";
C_add := SymplecticToAdditiveCode(C_classical);

printf "   -> C_add Dimension over GF(3): %o\n", Dimension(C_add);
printf "   -> Total codewords to search : 3^32 ≈ 1.85 x 10^15\n";
print "--------------------------------------------------------";

target_weight := 6; 

print "3. Starting Words() with NumWords := 1...";
print "   [WARNING: Magma will freeze right here. Press Ctrl+C to kill it.]";

time w_words := Words(C_add, target_weight : NumWords := 1);

print "--------------------------------------------------------";
print "TEST FAILED: Magma actually finished the computation!";
printf "Found %o word(s) of weight %o.\n", #w_words, target_weight;
print "--------------------------------------------------------";
quit;
