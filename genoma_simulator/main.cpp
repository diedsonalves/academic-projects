#include <iostream>
#include "genoma.h"

using namespace std;

int main() {
    Configuracao configuracao;   // Valores iniciais definidos em genoma.h.
    ResultadoMontagem resultado; // Guarda as informacoes da ultima montagem.
    bool dnaGerado = false;
    bool dnaMontado = false;
    int opcao = -1;

    // O menu se repete ate o usuario escolher 0.
    do {
        cout << "\n========================================\n";
        cout << "       SIMULADOR DE GENOMA HUMANO        \n";
        cout << "========================================\n";
        cout << "1 - Gerar DNA e reads\n";
        cout << "2 - Reconstruir DNA (overlap)\n";
        cout << "3 - Comparar as sequencias\n";
        cout << "4 - Executar simulacao completa\n";
        cout << "5 - Mostrar configuracoes\n";
        cout << "6 - Alterar configuracoes\n";
        cout << "0 - Sair\n";
        cout << "Escolha uma opcao: ";

        if (!(cin >> opcao)) {
            if (cin.eof()) break; // Encerra quando acaba a entrada.
            cin.clear();          // Limpa erro se for digitado texto.
            cin.ignore(10000, '\n');
            cout << "Opcao invalida! Digite um numero.\n";
            continue;
        }

        try {
            switch (opcao) {
                case 1:
                    executarSequenciamento(configuracao);
                    dnaGerado = true;
                    dnaMontado = false;
                    break;

                case 2:
                    if (!dnaGerado) {
                        cout << "Primeiro gere o DNA e os reads (opcao 1).\n";
                    } else {
                        dnaMontado = false;
                        resultado = executarMontagem(configuracao);
                        dnaMontado = true;
                    }
                    break;

                case 3:
                    if (!dnaMontado) {
                        cout << "Primeiro reconstrua o DNA (opcao 2).\n";
                    } else {
                        compararSequencias(resultado);
                    }
                    break;

                case 4:
                    // Faz as duas etapas e depois valida automaticamente.
                    executarSequenciamento(configuracao);
                    dnaGerado = true;
                    dnaMontado = false;
                    resultado = executarMontagem(configuracao);
                    dnaMontado = true;
                    compararSequencias(resultado);
                    break;

                case 5:
                    mostrarConfiguracoes(configuracao);
                    break;

                case 6:
                    if (alterarConfiguracoes(configuracao)) {
                        // Configuracoes novas exigem novas amostras.
                        dnaGerado = false;
                        dnaMontado = false;
                    }
                    break;

                case 0:
                    cout << "Encerrando o simulador.\n";
                    break;

                default:
                    cout << "Opcao invalida. Tente novamente.\n";
            }
        } catch (const exception& erro) {
            // Mostra o problema sem encerrar o programa.
            cout << "ERRO: " << erro.what() << '\n';
        }
    } while (opcao != 0);

    return 0;
}
