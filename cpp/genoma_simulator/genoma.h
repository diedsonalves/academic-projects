#ifndef GENOMA_H
#define GENOMA_H

#include <cstddef>  // size_t: tamanho de vetores e strings
#include <random>   // mt19937_64: gerador de numeros aleatorios
#include <string>   // string: sequencias de DNA
#include <vector>   // vector: lista de reads e contigs

using namespace std;

// Struct: agrupa os parametros do experimento.
// Voce pode alterar estes valores para testar outros cenarios.
struct Configuracao {
    size_t tamanhoDNA = 240;
    size_t quantidadeReads = 120;
    size_t tamanhoMinRead = 35;
    size_t tamanhoMaxRead = 55;
    size_t sobreposicaoMinima = 12;
};

// Struct: guarda o resultado do algoritmo de montagem.
// Se sobrar mais de um contig, a montagem nao ficou completa.
struct ResultadoMontagem {
    vector<string> contigs;
    size_t quantidadeFusoes = 0;
};

// DECLARACOES DAS FUNCOES (as implementacoes ficam em genoma.cpp).

// Etapa 1: sequenciador.
string gerarDNA(size_t tamanho, mt19937_64& gerador);
vector<string> gerarReads(const string& dna,
                                   const Configuracao& configuracao,
                                   mt19937_64& gerador);

// Etapa 2: montador por sobreposicao (overlap).
size_t calcularSobreposicao(const string& esquerda,
                                const string& direita,
                                size_t minimo);
ResultadoMontagem montarDNA(const vector<string>& reads,
                            size_t sobreposicaoMinima);

// Arquivos TXT: gravacao e leitura dos dados.
void prepararPasta(const string& pasta);
void salvarSequencia(const string& nomeArquivo, const string& dna);
void salvarReads(const string& nomeArquivo,
                 const vector<string>& reads);
vector<string> lerReads(const string& nomeArquivo);

// Funcoes que organizam as etapas e simplificam as chamadas no main.
void executarSequenciamento(const Configuracao& configuracao);
ResultadoMontagem executarMontagem(const Configuracao& configuracao);
bool compararSequencias(const ResultadoMontagem& resultado);
void mostrarConfiguracoes(const Configuracao& configuracao);
bool alterarConfiguracoes(Configuracao& configuracao);

#endif // GENOMA_H
