CXX = g++ 	# compilateur
SRC = src/afficheur.cpp src/matrice_tridiagonale.cpp src/fonction.cpp # fichiers sources
CXXFLAGS = -Wall -DDEBUG -std=c++20 # options de compilation
SFML_FLAGS = -lsfml-graphics -lsfml-window -lsfml-system # bibliothèques SFML
OBJDIR = build
RES = resultats
# fichiers objets
OBJS_MAIN =$(OBJDIR)/afficheur.o $(OBJDIR)/matrice_tridiagonale.o  $(OBJDIR)/fonction.o


#Targets
Target = afficheur

all: $(Target) #cible par défaut

$(OBJDIR): #crée le dossier build s'il n'existe pas
	mkdir -p $(OBJDIR)

$(Target): $(OBJS_MAIN) 	#cible principale
	$(CXX) $(CXXFLAGS) -o $(Target) $(OBJS_MAIN) $(SFML_FLAGS)

$(OBJDIR)/%.o: src/%.cpp $(OBJDIR) # règle de compilation des fichiers .cpp en .o
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean: #cible nettoyage
	rm -rf $(OBJDIR) $(Target) $(RES)
run_afficheur: $(Target)
	./$(Target)