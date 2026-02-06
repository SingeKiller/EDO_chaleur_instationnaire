CXX = g++ 	# compilateur
SRC = src/main.cpp src/matrice_tridiagonale.cpp src/matrice.cpp src/tests.cpp # fichiers sources
CXXFLAGS = -Wall -DDEBUG -std=c++20 # options de compilation
OBJDIR = build
RES = resultats
# fichiers objets
OBJS = $(OBJDIR)/main.o $(OBJDIR)/matrice_tridiagonale.o $(OBJDIR)/matrice.o $(OBJDIR)/tests.o
OPTIM_FLAGS = -O3

#Targets
Target = main

all: $(Target) #cible par défaut

$(OBJDIR): #crée le dossier build s'il n'existe pas
	mkdir -p $(OBJDIR)

$(Target): $(OBJS) 	#cible principale
	$(CXX) $(CXXFLAGS) -o $(Target) $(OBJS)

$(OBJDIR)/%.o: src/%.cpp $(OBJDIR) # règle de compilation des fichiers .cpp en .o
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean: #cible nettoyage
	rm -rf $(OBJDIR) $(Target) $(RES)




.PHONY: run_q3 run_q6 plot_q3 plot_q6 gnuplot_q3 gnuplot_q6


run_q3: $(Target)
	@printf "2\n" | ./$(Target)


run_q6: $(Target)
	@printf "9\n" | ./$(Target)


plot_q3: run_q3
	@cd src && gnuplot plot_q3.gnu

# Alias demandé
gnuplot_q3: plot_q3

plot_q6: run_q6
	@cd src && gnuplot plot_q6.gnu

# Alias demandé
gnuplot_q6: plot_q6