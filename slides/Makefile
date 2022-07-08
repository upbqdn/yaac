# Tools
LATEXMK = latexmk -interaction=nonstopmode
RM = rm -f

# Project-specific settings
DOCNAME = slides

# Targets
all: doc
doc: pdf
pdf: $(DOCNAME).pdf

# Rules
%.pdf: %.tex
	$(LATEXMK) -pdf -M -MP -MF $*.d $*
	$(RM) *.fdb_latexmk
	$(RM) *.snm
	$(RM) *.toc
	$(RM) *.fls
	$(RM) *.nav
	$(RM) *.out
	$(RM) *.d

mostlyclean:
	$(LATEXMK) -silent -c
	$(RM) *.bbl

clean: mostlyclean
	$(LATEXMK) -silent -C
	$(RM) *.run.xml *.synctex.gz
	$(RM) *.d

.PHONY: all clean doc mostlyclean pdf

# Include auto-generated dependencies
-include *.d
