# Value in column 1. x, y and z are the Cartesian forces in Ry/bohr.
function score(x,y,z) {
    return sqrt(x*x+y*y+z*z)
}

# Read a single, fixed-ion pw.x calculation in the original VESTA order.
function finite(v) {
    return v ~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([Ee][-+]?[0-9]+)?$/ && v+0 < 1e10 && v+0 > -1e10
}
function stopwith(msg) {
    print "CHECK - " msg > "/dev/stderr"
    bad=1
}
/Program PWSCF/ { starts++ }
/number of atoms\/cell/ { atoms=$NF }
/number of atomic types/ { types=$NF }
/number of electrons[[:space:]]*=/ { electrons=$NF }
/number of Kohn-Sham states/ { bands=$NF }
/convergence has been achieved/ { scf++ }
/JOB DONE/ { done++ }
/^[[:space:]]*![[:space:]]*total energy/ { energy++; if (!finite($(NF-1))) stopwith("energy") }
/not achieved|Error in routine|MPI_ABORT|SIGSEGV|SIGFPE/ { stopwith($0) }
/number of atoms\/cell|number of atomic types|number of electrons[[:space:]]*=|number of Kohn-Sham states|number of k points[[:space:]]*=|smearing, width|Fermi energy|convergence has been achieved|total SCF correction|PWSCF[[:space:]]*:|JOB DONE|IEEE|[Ww]arning|^[[:space:]]*!/ {
    print $0 > "/dev/stderr"
}
$1=="atom" && $3=="type" && $5=="force" && $6=="=" {
    i=$2+0
    expected=(i<=15 ? 1 : (i<=31 ? 2 : 3))
    if (i<1 || i>32 || i!=int(i) || seen[i]++ || $4!=expected || NF!=9) stopwith("atom numbering or type")
    if (!finite($7) || !finite($8) || !finite($9)) stopwith("invalid force")
    fx[i]=$7; fy[i]=$8; fz[i]=$9; rows++
}
END {
    if (starts!=1 || scf!=1 || done!=1 || energy!=1) stopwith("need exactly one completed, converged SCF")
    if (atoms!=32 || types!=3 || electrons!=409 || bands!=240) stopwith("expected 32 atoms, 3 types, 409 electrons and 240 bands")
    if (rows!=32) stopwith("expected 32 force rows, got " (rows+0))
    if (bad) exit 1
    print "32 forces | score  atom  element  Fx  Fy  Fz | Ry/bohr" > "/dev/stderr"
    for (i=1;i<=32;i++) {
        label=(i<=15 ? "Zn" : (i<=31 ? "O" : "In"))
        printf "%.10f  %2d  %-2s %12.8f %12.8f %12.8f\n", score(fx[i],fy[i],fz[i]),i,label,fx[i],fy[i],fz[i]
    }
}
