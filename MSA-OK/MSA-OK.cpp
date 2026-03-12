#include <iostream>
#include <vector>
#include <algorithm>
#include <ctime>
#include <string>
#include<chrono>
using namespace std;

struct Parametry {
    int match = 1;      // dopasowanie
    int mismatch = -1;  // niedopasowanie
    int g_open = -2;    // otwarcie przerwy
    int g_next = -1;    // kontynuacja przerwy
};

// Generator instancji 
vector<string> generatorInstancji(int liczbaSekwencji, int dlugosc) {
    vector<string> instancja;
    char nukleotydy[] = { 'A', 'C', 'G', 'T' };

    for (int i = 0; i < liczbaSekwencji; i++) {
        string s = "";
        for (int j = 0; j < dlugosc; j++) {
            s += nukleotydy[rand() % 4];
        }
        instancja.push_back(s);
    }
    return instancja;
}

// ============ FUNKCJE OCENY ============

// Oblicza punkty dla pary sekwencji (z uwzglednieniem gap open/extend)
//Odpowiada za obliczenie wyniku dopasowania dla jednej konkretnej pary sekwencji 
// Nag³ówek przyjmuje dwa wyrównane ci¹gi string przez sta³¹ referencjê i strukturê parametrów p 

int punktyPary(const string& A, const string& B, const Parametry& p) {
    int score = 0; //licznik ca³kowitego wyniku dla pary, któr¹ analizujemy 
    int prev = 0;  // 0=nic, 1=gap w A, 2=gap w B --> przechowuje informacjê co by³o w poprzedniej kolumnie 

    for (size_t i = 0; i < A.size(); i++) { //pêtla przechodzi przez ka¿d¹ kolumnê 
        //Obie sekwencje maj¹ t¹ sam¹ d³ugoœæ (s¹ wyrównane znakami -) 
        char a = A[i]; //pobranie znaków z aktualnej pozycji 
        char b = B[i]; //pobranie znaków z aktualnej pozycji 

        //Dopasowanie 
        //Oba znaki s¹ nukleotydami 
        if (a != '-' && b != '-') {
            // Obie litery
            score += (a == b ? p.match : p.mismatch);
            prev = 0; //nie by³o przerwy 
        }
        //Przerwa w sekwencji A i nukleotyd w sekwencji B 
        else if (a == '-' && b != '-') {
            // Gap w A
            score += (prev == 1 ? p.g_next : p.g_open);
            prev = 1; //pamiêtamu przerwê w A 
        }
        //Przerwa w sekwencji B 
        // 
        else if (a != '-' && b == '-') {
            // Gap w B
            score += (prev == 2 ? p.g_next : p.g_open);
            prev = 2;
        }
        //same przerwy 
        else {
            // Oba gapy - brak punktow
            prev = 0;
        }
    }
    return score;
}

// Oblicza calkowity wynik wyrownania (suma po wszystkich parach)
int obliczWynik(const vector<string>& wyrownanie, const Parametry& p) {
    int total = 0;
    int m = wyrownanie.size();

    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            total += punktyPary(wyrownanie[i], wyrownanie[j], p);
        }
    }
    return total;
}

// Struktura kandydata do RCL
struct Kandydat {
    int delta;           // przyrost punktow
    vector<int> take;    //decyzja binarna 
};

// Oblicza przyrost punktow dla jednej kolumny
int deltaKolumny(const vector<string>& instancja,
    const vector<int>& pos,
    const vector<string>& aln,
    const vector<int>& take,
    const Parametry& p) {
    int m = instancja.size();
    int delta = 0;

    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            // Znaki w nowej kolumnie
            char ci = (take[i] && pos[i] < (int)instancja[i].size())
                ? instancja[i][pos[i]] : '-';
            char cj = (take[j] && pos[j] < (int)instancja[j].size())
                ? instancja[j][pos[j]] : '-';

            // Poprzednie znaki (do rozroznienia open/extend)
            char pi = aln[i].empty() ? '?' : aln[i].back();
            char pj = aln[j].empty() ? '?' : aln[j].back();

            if (ci != '-' && cj != '-') {
                delta += (ci == cj ? p.match : p.mismatch);
            }
            else if (ci == '-' && cj != '-') {
                bool extend = (pi == '-' && pj != '-');
                delta += (extend ? p.g_next : p.g_open);
            }
            else if (ci != '-' && cj == '-') {
                bool extend = (pi != '-' && pj == '-');
                delta += (extend ? p.g_next : p.g_open);
            }
            // gap-gap = 0
        }
    }
    return delta;
}

// Zachlanna faza konstrukcyjna z RCL
vector<string> fazaKonstrukcyjna(const vector<string>& instancja,
    const Parametry& p,
    int rozmiarRCL,
    int liczbaKandydatow) {
    int m = instancja.size();
    vector<int> pos(m, 0);      // pozycja w kazdej sekwencji
    vector<string> aln(m);       // budowane wyrownanie

    // Sprawdza czy wszystkie sekwencje sa juz uzyte
    auto czyKoniec = [&]() -> bool {
        for (int i = 0; i < m; i++) {
            if (pos[i] < (int)instancja[i].size()) return false;
        }
        return true;
        };

    // Buduj kolumna po kolumnie
    while (!czyKoniec()) {
        vector<Kandydat> kandydaci;

        // Generuj losowych kandydatow
        for (int k = 0; k < liczbaKandydatow; k++) {
            vector<int> take(m, 0);
            int ileLiter = 0;

            // Losujemy kto bierze litere
            for (int i = 0; i < m; i++) {
                if (pos[i] < (int)instancja[i].size()) {
                    take[i] = rand() % 2;
                    if (take[i]) ileLiter++;
                }
            }

            // Wymus przynajmniej jedna litere (kolumna z samych gapow nie ma sensu)
            if (ileLiter == 0) {
                for (int i = 0; i < m; i++) {
                    if (pos[i] < (int)instancja[i].size()) {
                        take[i] = 1;
                        break;
                    }
                }
            }

            Kandydat kk;
            kk.take = take;
            kk.delta = deltaKolumny(instancja, pos, aln, take, p);
            kandydaci.push_back(kk);
        }

        // Dodaj kandydata "greedy" - wszyscy biora litery
        {
            vector<int> take(m, 0);
            for (int i = 0; i < m; i++) {
                if (pos[i] < (int)instancja[i].size()) take[i] = 1;
            }
            Kandydat kk;
            kk.take = take;
            kk.delta = deltaKolumny(instancja, pos, aln, take, p);
            kandydaci.push_back(kk);
        }

        // Sortuj kandydatow od najlepszego (zachlannosc)
        sort(kandydaci.begin(), kandydaci.end(),
            [](const Kandydat& a, const Kandydat& b) {
                return a.delta > b.delta;
            });

        // RCL: losuj z najlepszych (losowosc)
        int topN = min(rozmiarRCL, (int)kandydaci.size());
        int idx = rand() % topN;
        vector<int> wybrany = kandydaci[idx].take;

        // Dopisz kolumne do wyrownania
        for (int i = 0; i < m; i++) {
            if (wybrany[i] && pos[i] < (int)instancja[i].size()) {
                aln[i].push_back(instancja[i][pos[i]]);
                pos[i]++;
            }
            else {
                aln[i].push_back('-');
            }
        }
    }

    return aln;
}

void lokalnePrzeszukiwanie(vector<string>& rozwiazanie,
    const Parametry& p,
    int limitProb) {
    int obecnyWynik = obliczWynik(rozwiazanie, p);
    int wiersze = rozwiazanie.size();
    int kolumny = rozwiazanie[0].size();

    for (int k = 0; k < limitProb; k++) {
        int r = rand() % wiersze;
        int c = rand() % (kolumny - 1);

        char x = rozwiazanie[r][c];
        char y = rozwiazanie[r][c + 1];

        // Tylko zamiana gap <-> litera (nie litera <-> litera)
        bool moznaZamienic = (x == '-' && y != '-') || (x != '-' && y == '-');
        if (!moznaZamienic) continue;

        // Probuj zamiane
        swap(rozwiazanie[r][c], rozwiazanie[r][c + 1]);
        int nowyWynik = obliczWynik(rozwiazanie, p);

        if (nowyWynik > obecnyWynik) {
            obecnyWynik = nowyWynik;  // Akceptuj
        }
        else {
            swap(rozwiazanie[r][c], rozwiazanie[r][c + 1]);  // Cofnij
        }
    }
}
// ============ AUTOMATYCZNY TESTER (BENCHMARK) ============

int main() {
    srand((unsigned)time(NULL));
    Parametry p; // Domyœlne wagi punktacji

    // --- KONFIGURACJA TESTÓW ---
    // 1. D³ugoœci sekwencji do przetestowania
    vector<int> testowaneDlugosci = { 50, 100, 200, 400, 500 };

    // 2. Liczba sekwencji w instancji (sta³a czy zmienna?)
    int liczbaSekwencji = 5;

    // 3. Parametry GRASP do weryfikacji
    // Mo¿esz tu ustawiæ ró¿ne scenariusze
    vector<int> testyIteracji = { 10, 50, 100 }; // Ile razy startujemy od nowa
    vector<int> testyLocalSearch = { 0, 100, 500 }; // Ile poprawek robimy
    int stalyRCL = 5; // Rozmiar listy kandydatów
    int stalyKandydaci = 20; // Próbkowanie kolumn

    // Nag³ówek CSV (do Excela)
    cout << "Dlugosc_Seq;Liczba_Seq;Iteracje_GRASP;Kroki_LocalSearch;Czas_ms;Score_SP" << endl;

    // --- G£ÓWNA PÊTLA TESTOWA ---

    // A. Pêtla po d³ugoœciach sekwencji
    for (int len : testowaneDlugosci) {

        // Generujemy instancjê RAZ dla danej d³ugoœci, ¿eby porównywaæ parametry na tych samych danych
        // (Chyba ¿e chcesz uœredniaæ wyniki z wielu instancji - wtedy to te¿ trzeba w pêtlê)
        vector<string> instancja = generatorInstancji(liczbaSekwencji, len);

        // B. Pêtla po liczbie iteracji algorytmu
        for (int it : testyIteracji) {

            // C. Pêtla po g³êbokoœci Local Search
            for (int ls : testyLocalSearch) {

                // === START POMIARU CZASU ===
                auto start = chrono::high_resolution_clock::now();

                // Zmienne na najlepszy wynik w tym przebiegu
                int najlepszyWynik = -999999999;

                // W³aœciwy algorytm GRASP
                for (int i = 0; i < it; i++) {
                    // Faza 1: Konstrukcja
                    vector<string> rozwiazanie = fazaKonstrukcyjna(instancja, p, stalyRCL, stalyKandydaci);

                    // Faza 2: Local Search
                    if (ls > 0) {
                        lokalnePrzeszukiwanie(rozwiazanie, p, ls);
                    }

                    // Ocena
                    int wynik = obliczWynik(rozwiazanie, p);
                    if (wynik > najlepszyWynik) {
                        najlepszyWynik = wynik;
                    }
                }

                // === KONIEC POMIARU CZASU ===
                auto end = chrono::high_resolution_clock::now();
                auto duration = chrono::duration_cast<chrono::milliseconds>(end - start);

                // Wypisanie wyniku w formacie CSV
                cout << len << ";"
                    << liczbaSekwencji << ";"
                    << it << ";"
                    << ls << ";"
                    << duration.count() << ";"
                    << najlepszyWynik << endl;
            }
        }
    }

    return 0;
}