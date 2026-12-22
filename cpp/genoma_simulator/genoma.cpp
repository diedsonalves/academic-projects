#include "genoma.h"  // Assinaturas e structs declaradas no cabecalho.

#include <algorithm>   // min, shuffle, sort
#include <chrono>      // semente com o horario atual, como nos exemplos da aula
#include <iostream>    // mensagens para o usuario
#include <filesystem>  // filesystem::create_directories
#include <fstream>     // ofstream e ifstream
#include <stdexcept>   // invalid_argument e runtime_error

using namespace std;

// ===============================================================
// ETAPA 1 - SEQUENCIADOR: gerar a fita original e os reads.
// ===============================================================

string gerarDNA(size_t tamanho, mt19937_64& gerador) {
    if (tamanho == 0) {
        throw invalid_argument("O tamanho do DNA deve ser maior que zero.");
    }

    const string bases = "ATCG"; // Quatro bases nitrogenadas.
    uniform_int_distribution<int> sortearBase(0, 3); //define uma distribuição uniforme de números inteiros

    string dna;
    dna.reserve(tamanho); // Reserva memoria para evitar realocacoes frequentes.

    for (size_t i = 0; i < tamanho; ++i) {
        dna += bases[sortearBase(gerador)]; // Adiciona uma base sorteada.
    }
    return dna;
}

vector<string> gerarReads(const string& dna, const Configuracao& configuracao, mt19937_64& gerador) {
    //O configuração declarado acima serve para informar qual o tamanho max, min, sobreposição e quantidade dos reads
    // Validacao: evita intervalos invalidos e acessos fora do DNA.
    if (configuracao.tamanhoMinRead == 0 ||
        configuracao.tamanhoMaxRead < configuracao.tamanhoMinRead ||
        configuracao.tamanhoMaxRead > dna.size() ||
        configuracao.sobreposicaoMinima == 0 ||
        configuracao.sobreposicaoMinima >= configuracao.tamanhoMinRead ||
        configuracao.quantidadeReads == 0) {
        throw invalid_argument("Configuracao invalida para gerar reads.");
    }

    uniform_int_distribution<size_t> sortearTamanho(configuracao.tamanhoMinRead, configuracao.tamanhoMaxRead);

    // Ultimo inicio que permite ler, no minimo, tamanhoMinRead bases.
    const size_t ultimoInicio = dna.size() - configuracao.tamanhoMinRead;
    uniform_int_distribution<size_t> sortearInicio(0, ultimoInicio);

    vector<string> reads;
    reads.reserve(configuracao.quantidadeReads);

    // Funcao local (lambda): extrai um read a partir de certa posicao.
    // min impede que o fragmento ultrapasse a ultima base.
    auto extrairRead = [&](size_t inicio) {
        const size_t tamanho = min(sortearTamanho(gerador), dna.size() - inicio);
        //sortearTamanho(gerador): Sorteia um tamanho aleatório entre tamanhoMinRead e tamanhoMaxRead.
        //dna.size() - inicio: Calcula quantas bases ainda restam do ponto inicio até o fim de dna.
        //min(...): Escolhe o menor valor entre o tamanho sorteado e as bases restantes.
        return dna.substr(inicio, tamanho);
    };

    // COBERTURA: garante uma cadeia de reads do inicio ate o fim.
    // O salto e aleatorio, mas nao excede tamanhoMinRead - sobreposicaoMinima.
    // Assim, vizinhos da cadeia se sobrepoem pelo menos no minimo exigido.
    const size_t saltoMaximo = configuracao.tamanhoMinRead -
                                    configuracao.sobreposicaoMinima;
    uniform_int_distribution<size_t> sortearSalto(1, saltoMaximo);
    size_t inicio = 0;

    while (inicio < ultimoInicio) {
        if (reads.size() >= configuracao.quantidadeReads) {
            throw invalid_argument(
                "Poucos reads para cobertura completa. Aumente quantidadeReads.");
        }
        // Adiciona o valor no vetor utilizando o push_back
        reads.push_back(extrairRead(inicio));
        inicio = min(ultimoInicio, inicio + sortearSalto(gerador));
    }
    if (reads.size() >= configuracao.quantidadeReads) {
        throw invalid_argument(
            "Poucos reads para cobertura completa. Aumente quantidadeReads.");
    }
    reads.push_back(extrairRead(ultimoInicio)); // Cobre a ultima base do DNA.

    // Sorteia os reads restantes, com posicoes e tamanhos variaveis.
    while (reads.size() < configuracao.quantidadeReads) {
        reads.push_back(extrairRead(sortearInicio(gerador)));
    }

    // Embaralha: o montador nao pode receber a ordem original dos fragmentos.
    shuffle(reads.begin(), reads.end(), gerador);
    return reads;
}

// ===============================================================
// ETAPA 2 - MONTADOR: comparar sufixos/prefixos e unir reads.
// NAO utiliza a sequencia original para montar.
// ===============================================================

size_t calcularSobreposicao(const string& esquerda,
                                const string& direita,
                                size_t minimo) {
    const size_t limite = min(esquerda.size(), direita.size());
    if (minimo == 0 || limite < minimo) {
        return 0;
    }

    // Comeca da maior sobreposicao possivel; para quando achar a primeira.
    for (size_t k = limite; k >= minimo; --k) {
        // Compara ultimas k bases de 'esquerda' com primeiras k de 'direita'.
        if (esquerda.compare(esquerda.size() - k, k, direita, 0, k) == 0) {
            return k;
        }
    }
    return 0; // Nenhuma sobreposicao atinge o minimo.
}

// Funcao auxiliar usada somente dentro deste arquivo (por isso 'static').
// Descarta reads inteiros que ja aparecem dentro de outros reads maiores.
static void removerFragmentosContidos(vector<string>& fragmentos) {
    // Ordena do maior para o menor, facilitando a remocao dos contidos.
    sort(fragmentos.begin(), fragmentos.end(),
              [](const string& a, const string& b) {
                  if (a.size() != b.size()) return a.size() > b.size();
                  return a < b; // Desempate para manter resultado reproduzivel.
              });

    vector<string> filtrados;
    for (const string& fragmento : fragmentos) {
        bool contido = false;
        for (const string& maior : filtrados) {
            if (maior.find(fragmento) != string::npos) {
                contido = true;
                break;
            }
        }
        if (!contido) {
            filtrados.push_back(fragmento);
        }
    }
    fragmentos = filtrados; // Referencia: altera o vetor recebido.
}

ResultadoMontagem montarDNA(const vector<string>& reads,
                            size_t sobreposicaoMinima) {
    if (sobreposicaoMinima == 0) {
        throw invalid_argument("A sobreposicao minima deve ser positiva.");
    }

    // Copia os reads. A lista original do arquivo permanece inalterada.
    vector<string> fragmentos = reads;
    ResultadoMontagem resultado;

    while (true) {
        removerFragmentosContidos(fragmentos);
        if (fragmentos.size() < 2) break; // Nao ha mais pares para analisar.

        size_t melhorOverlap = 0;
        size_t melhorEsquerda = 0;
        size_t melhorDireita = 0;

        // Procura a MAIOR sobreposicao em todos os pares orientados.
        // A->B nao e a mesma coisa que B->A!
        for (size_t i = 0; i < fragmentos.size(); ++i) {
            for (size_t j = 0; j < fragmentos.size(); ++j) {
                if (i == j) continue;
                const size_t overlap = calcularSobreposicao(
                    fragmentos[i], fragmentos[j], sobreposicaoMinima);
                if (overlap > melhorOverlap) {
                    melhorOverlap = overlap;
                    melhorEsquerda = i;
                    melhorDireita = j;
                }
            }
        }

        // Nao existe encaixe com o minimo exigido: montagem interrompida.
        if (melhorOverlap == 0) break;

        // Exemplo: ATCGTA + CGTAGG, com overlap 4, vira ATCGTAGG.
        // 'substr(melhorOverlap)' pega apenas as bases novas de B.
        const string unido = fragmentos[melhorEsquerda] +
                                  fragmentos[melhorDireita].substr(melhorOverlap);
        fragmentos[melhorEsquerda] = unido;
        fragmentos.erase(fragmentos.begin() + melhorDireita);
        ++resultado.quantidadeFusoes;
    }

    // Deixa o maior contig na primeira posicao, caso sobrem varios.
    removerFragmentosContidos(fragmentos);
    resultado.contigs = fragmentos;
    return resultado;
}

// ===============================================================
// ARQUIVOS TXT: criar pasta, gravar e ler os reads.
// ===============================================================

void prepararPasta(const string& pasta) {
    filesystem::create_directories(pasta);
}

void salvarSequencia(const string& nomeArquivo, const string& dna) {
    ofstream arquivo(nomeArquivo);
    if (!arquivo.is_open()) {
        throw runtime_error("Nao foi possivel criar: " + nomeArquivo);
    }
    arquivo << dna << '\n';
    if (!arquivo) {
        throw runtime_error("Erro ao gravar: " + nomeArquivo);
    }
}

void salvarReads(const string& nomeArquivo,
                 const vector<string>& reads) {
    ofstream arquivo(nomeArquivo);
    if (!arquivo.is_open()) {
        throw runtime_error("Nao foi possivel criar: " + nomeArquivo);
    }
    // Salva um fragmento por linha, sem guardar sua posicao original.
    for (const string& read : reads) {
        arquivo << read << '\n';
    }
    if (!arquivo) {
        throw runtime_error("Erro ao gravar: " + nomeArquivo);
    }
}

vector<string> lerReads(const string& nomeArquivo) {
    ifstream arquivo(nomeArquivo);
    if (!arquivo.is_open()) {
        throw runtime_error("Nao foi possivel abrir: " + nomeArquivo);
    }

    vector<string> reads;
    string linha;
    while (getline(arquivo, linha)) {
        if (!linha.empty()) reads.push_back(linha);
    }
    if (arquivo.bad()) {
        throw runtime_error("Erro ao ler: " + nomeArquivo);
    }
    return reads;
}

// ===============================================================
// FUNCOES DE APOIO AO MENU
// O main chama estas funcoes, em vez de repetir muitos comandos.
// ===============================================================

void executarSequenciamento(const Configuracao& configuracao) {
    unsigned int semente = chrono::system_clock::now().time_since_epoch().count();
    mt19937_64 gerador(semente);

    // ETAPA 1: gera a fita original e extrai reads aleatorios.
    string dna = gerarDNA(configuracao.tamanhoDNA, gerador);
    vector<string> reads = gerarReads(dna, configuracao, gerador);

    prepararPasta("saida");
    salvarSequencia("saida/sequencia_original.txt", dna);
    salvarReads("saida/reads.txt", reads);

    // Apaga uma montagem antiga: ainda nao reconstruimos esta nova fita.
    filesystem::remove("saida/sequencia_reconstruida.txt");

    cout << "\nDNA e reads gerados com sucesso!\n";
    cout << "Tamanho do DNA: " << dna.size() << " bases\n";
    cout << "Quantidade de reads: " << reads.size() << "\n";
    cout << "Semente utilizada: " << semente << "\n";
    cout << "Arquivos: saida/sequencia_original.txt e saida/reads.txt\n";
}

ResultadoMontagem executarMontagem(const Configuracao& configuracao) {
    // ETAPA 2: recebe SOMENTE os reads gravados em reads.txt.
    // A sequencia original nao entra na funcao montarDNA.
    vector<string> reads = lerReads("saida/reads.txt");
    if (reads.empty()) {
        throw invalid_argument("O arquivo de reads esta vazio.");
    }

    ResultadoMontagem resultado = montarDNA(reads, configuracao.sobreposicaoMinima);

    // Salva o contig maior. Se existirem varios, informa que a
    // reconstrucao ainda esta incompleta (na validacao abaixo).
    string reconstruida = "";
    if (!resultado.contigs.empty()) {
        reconstruida = resultado.contigs[0];
    }
    salvarSequencia("saida/sequencia_reconstruida.txt", reconstruida);

    cout << "\nMontagem realizada!\n";
    cout << "Fusoes feitas: " << resultado.quantidadeFusoes << "\n";
    cout << "Contigs restantes: " << resultado.contigs.size() << "\n";
    cout << "Tamanho do maior contig: " << reconstruida.size() << " bases\n";
    cout << "Arquivo: saida/sequencia_reconstruida.txt\n";
    if (resultado.contigs.size() != 1) {
        cout << "AVISO: sobraram varios contigs; a montagem ficou incompleta.\n";
    }
    return resultado;
}

// Funcao auxiliar: le uma unica sequencia de DNA de um arquivo TXT.
static string lerSequencia(const string& nomeArquivo) {
    ifstream arquivo(nomeArquivo);
    if (!arquivo.is_open()) {
        throw runtime_error("Nao foi possivel abrir: " + nomeArquivo);
    }
    string sequencia;
    getline(arquivo, sequencia);
    if (arquivo.bad()) {
        throw runtime_error("Erro ao ler: " + nomeArquivo);
    }
    return sequencia;
}

bool compararSequencias(const ResultadoMontagem& resultado) {
    // SOMENTE AGORA consultamos o DNA original, para validar o resultado.
    string original = lerSequencia("saida/sequencia_original.txt");
    string reconstruida = lerSequencia("saida/sequencia_reconstruida.txt");

    bool sucesso = resultado.contigs.size() == 1 && original == reconstruida;

    cout << "\n========== COMPARACAO FINAL ==========\n";
    cout << "DNA original:     " << original << "\n";
    cout << "DNA reconstruido: " << reconstruida << "\n";
    if (sucesso) {
        cout << "RESULTADO: SUCESSO! Sequencias identicas.\n";
    } else {
        cout << "RESULTADO: FALHA ou montagem incompleta.\n";
    }
    return sucesso;
}

void mostrarConfiguracoes(const Configuracao& configuracao) {
    cout << "\n========== CONFIGURACOES ==========\n";
    cout << "Tamanho do DNA:        " << configuracao.tamanhoDNA << "\n";
    cout << "Quantidade de reads:   " << configuracao.quantidadeReads << "\n";
    cout << "Tamanho minimo read:   " << configuracao.tamanhoMinRead << "\n";
    cout << "Tamanho maximo read:   " << configuracao.tamanhoMaxRead << "\n";
    cout << "Sobreposicao minima:   " << configuracao.sobreposicaoMinima << "\n";
}

// Le um parametro inteiro sem deixar o programa travar se digitarem letras.
static bool lerParametro(const string& pergunta, size_t& valor) {
    cout << pergunta;
    if (!(cin >> valor)) {
        cin.clear();
        cin.ignore(10000, '\n');
        return false;
    }
    return true;
}

bool alterarConfiguracoes(Configuracao& configuracao) {
    // Alteramos uma copia. Se algum valor for invalido,
    // as configuracoes anteriores permanecem como estavam.
    Configuracao nova = configuracao;
    cout << "\n========== ALTERAR CONFIGURACOES ==========\n";

    if (!lerParametro("Tamanho do DNA (2 a 1000): ", nova.tamanhoDNA) ||
        !lerParametro("Quantidade de reads (2 a 250): ", nova.quantidadeReads) ||
        !lerParametro("Tamanho minimo dos reads: ", nova.tamanhoMinRead) ||
        !lerParametro("Tamanho maximo dos reads: ", nova.tamanhoMaxRead) ||
        !lerParametro("Sobreposicao minima: ", nova.sobreposicaoMinima)) {
        cout << "Digite apenas numeros inteiros. Configuracoes mantidas.\n";
        return false;
    }

    // Limites apenas para manter o prototipo rapido e evitar travamentos.
    if (nova.tamanhoDNA < 2 || nova.tamanhoDNA > 1000 ||
        nova.quantidadeReads < 2 || nova.quantidadeReads > 250 ||
        nova.tamanhoMinRead < 2 ||
        nova.tamanhoMaxRead < nova.tamanhoMinRead ||
        nova.tamanhoMaxRead > nova.tamanhoDNA ||
        nova.sobreposicaoMinima == 0 ||
        nova.sobreposicaoMinima >= nova.tamanhoMinRead) {
        cout << "Valores invalidos. Configuracoes anteriores mantidas.\n";
        return false;
    }

    configuracao = nova;
    cout << "Configuracoes alteradas! Gere novos reads para aplica-las.\n";
    return true;
}
