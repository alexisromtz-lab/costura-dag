/* Buscador exacto para z(9,9;4,4) en representacion dispersa B = 1 - Z.
 *
 * B es una matriz 9x9 binaria con w unos.  La condicion "Z no tiene 4x4
 * todo-uno" equivale a: B no tiene 4x4 todo-cero, es decir, para toda
 * seleccion de 4 filas R, la union de sus soportes tiene >= 6 columnas.
 * Equivalente: todo subconjunto U de 5 columnas contiene a lo sumo 3
 * soportes de fila.
 *
 * Uso: ./z994_search <mode> d1 d2 ... d9 [cap]
 *   mode 0 = conteo de 5-conjuntos (U => <=3 soportes)
 *   mode 1 = union directa de 4 filas (>=6 columnas)
 *   d1..d9 = perfil de fila ordenado no creciente, suma w
 *
 * Simetria: las filas se ordenan por grado no creciente y, dentro del
 * mismo grado, por mascara no decreciente.  Por permutacion de columnas
 * se fija el soporte de la fila 0 (de grado maximo) al prefijo
 * {0,...,d1-1}.  Todo representante de toda orbita S9xS9 tiene una copia
 * canonica con estas normas, de modo que el agotamiento es completo.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

static int prof[9];
static int masks_by[10][512], nmasks[10];
static int five_list[126], five_n = 0;
static int contain_list[512][126], contain_len[512];
static int contain_cnt[126];
static int chosen[9], found[9];
static long long nodes, cap, sol_count;
static bool aborted;
static int mode;

static void gen5(int start, int k, int mask) {
    if (k == 0) { five_list[five_n++] = mask; return; }
    for (int b = start; b <= 9 - k; b++) gen5(b + 1, k - 1, mask | (1 << b));
}

static void dfs(int i, int startIdx) {
    if (aborted) return;
    if (i == 9) {
        sol_count++;
        if (sol_count == 1) memcpy(found, chosen, sizeof(chosen));
        return;
    }
    int *lst = masks_by[prof[i]];
    int n = nmasks[prof[i]];
    for (int idx = startIdx; idx < n; idx++) {
        nodes++;
        if (nodes >= cap) { aborted = true; return; }
        int m = lst[idx];
        bool ok = true;
        if (mode == 0) {
            int *cl = contain_list[m];
            int len = contain_len[m];
            for (int t = 0; t < len; t++) {
                if (++contain_cnt[cl[t]] > 3) ok = false;
            }
            if (ok) {
                chosen[i] = m;
                int nxt = (i + 1 < 9 && prof[i + 1] == prof[i]) ? idx : 0;
                dfs(i + 1, nxt);
            }
            for (int t = 0; t < len; t++) contain_cnt[cl[t]]--;
        } else {
            if (i >= 3) {
                for (int a = 0; a < i && ok; a++)
                    for (int b = a + 1; b < i && ok; b++)
                        for (int c = b + 1; c < i && ok; c++) {
                            int u = m | chosen[a] | chosen[b] | chosen[c];
                            if (__builtin_popcount((unsigned)u) < 6) ok = false;
                        }
            }
            if (ok) {
                chosen[i] = m;
                int nxt = (i + 1 < 9 && prof[i + 1] == prof[i]) ? idx : 0;
                dfs(i + 1, nxt);
            }
        }
        if (aborted) return;
    }
}

int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "uso: %s mode d1..d9 [cap]\n", argv[0]); return 2; }
    mode = atoi(argv[1]);
    for (int i = 0; i < 9; i++) prof[i] = atoi(argv[i + 2]);
    cap = argc >= 12 ? atoll(argv[11]) : 2000000000LL;
    int sum = 0;
    for (int i = 0; i < 9; i++) sum += prof[i];
    for (int i = 0; i < 8; i++) if (prof[i] < prof[i + 1]) { fprintf(stderr, "perfil no ordenado\n"); return 2; }

    for (int pc = 0; pc <= 9; pc++) nmasks[pc] = 0;
    for (int m = 0; m < (1 << 9); m++) {
        int pc = __builtin_popcount((unsigned)m);
        masks_by[pc][nmasks[pc]++] = m;
    }
    gen5(0, 5, 0);
    if (five_n != 126) { fprintf(stderr, "five_n=%d != 126\n", five_n); return 2; }
    for (int m = 0; m < (1 << 9); m++) {
        contain_len[m] = 0;
        for (int k = 0; k < 126; k++)
            if ((five_list[k] & m) == m) contain_list[m][contain_len[m]++] = k;
    }
    memset(contain_cnt, 0, sizeof(contain_cnt));

    int m0 = (1 << prof[0]) - 1;
    if (m0 >= (1 << 9)) { fprintf(stderr, "grado invalido\n"); return 2; }
    chosen[0] = m0;
    if (mode == 0) {
        for (int t = 0; t < contain_len[m0]; t++) contain_cnt[contain_list[m0][t]]++;
    }
    int idx0 = 0;
    while (idx0 < nmasks[prof[0]] && masks_by[prof[0]][idx0] != m0) idx0++;

    nodes = 0; sol_count = 0; aborted = false;
    if (prof[1] == prof[0]) dfs(1, idx0); else dfs(1, 0);

    printf("RESULT mode=%d sum=%d prof=", mode, sum);
    for (int i = 0; i < 9; i++) printf("%s%d", i ? "," : "", prof[i]);
    printf(" nodes=%lld sols=%lld aborted=%d\n", nodes, sol_count, aborted ? 1 : 0);
    if (sol_count > 0) {
        printf("FOUND");
        for (int i = 0; i < 9; i++) printf(" %03x", found[i]);
        printf("\n");
    }
    return 0;
}
