SHELL=/bin/bash
summary/all.tex: gen
	echo '\summaryRule{Keto-enol isomerization -\textgreater{}}{\summaryRuleSpan{out/001_r_0_11300100}{out/001\_r\_0\_11300100}}{}{}{out/002_r_0_constraints.tex}' >> summary/all.tex
	echo '\summaryRule{Keto-enol isomerization \textless{}-}{\summaryRuleSpan{out/004_r_1_11300100}{out/004\_r\_1\_11300100}}{}{}{out/005_r_1_constraints.tex}' >> summary/all.tex
	echo '\summaryRule{Aldol Addition -\textgreater{}}{\summaryRuleSpan{out/007_r_2_11300100}{out/007\_r\_2\_11300100}}{}{}{out/008_r_2_constraints.tex}' >> summary/all.tex
	echo '\summaryRule{Aldol Addition \textless{}-}{\summaryRuleSpan{out/010_r_3_11300100}{out/010\_r\_3\_11300100}}{}{}{out/011_r_3_constraints.tex}' >> summary/all.tex
	echo '\summarySubsection{EventTrace}' >> summary/all.tex
	echo '\summaryPDF{out/012_eventTrace}{\texttt{out/012\_eventTrace}}' >> summary/all.tex
summary.pdf: summary/all.tex
	mod_post --mode compileSummary
include summary/MakefileImpl
include summary/MakefileDep
include summary/MakefileAllTarget
include summary/MakefileClean
