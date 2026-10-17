SHELL=/bin/bash
summary/all.tex: gen
	echo '\summarySubsection{EventTrace}' >> summary/all.tex
	echo '\summaryPDF{out/000_eventTrace}{\texttt{out/000\_eventTrace}}' >> summary/all.tex
summary.pdf: summary/all.tex
	mod_post --mode compileSummary
include summary/MakefileImpl
include summary/MakefileDep
include summary/MakefileAllTarget
include summary/MakefileClean
