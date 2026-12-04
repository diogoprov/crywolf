# Proposta: modelo multiespécies dinâmico com falsos positivos (`fp_occu_ms_dyn()`)

Escrita em 03/12/2026 pela sessão do crywolf, a partir do item "Modelo
multiespécies dinâmico (MSO multiestação)" do `roadmap-v2.md`. **Aprovada
pelo Diogo em 03/12/2026, como escrita**: as cinco perguntas do fim ficam com
a opção proposta, e o critério de continuação do protótipo é o do exemplo da
seção 6 (até 2× o tempo do `fp_occu_ms()` equivalente no desenho pequeno).

## Resumo

1. Função nova `fp_occu_ms_dyn()`. As APIs do `fp_occu_ms()` e do
   `fp_occu_dyn()` não mudam.
2. Cada espécie tem ocupação inicial, colonização e extinção próprias. Os
   coeficientes de cada uma vêm de distribuições da comunidade, como a
   ocupação no `fp_occu_ms()`.
3. A observação é a do `fp_occu_ms()`, sem mudança: detecção verdadeira e
   falso positivo por espécie, verificação, gravador e as opções
   `by_species`, `random_fp`, `fp_group` e `random_ver`.
4. O primeiro passo é um protótipo em `dev/ms-dyn/` para medir o custo.
   A implementação no pacote só começa se o custo for aceitável.
5. Validação por simulação e SBC na AWS, com a receita de `dev/dyn-sim/aws/`.

## 1. Dados

- `fp_data()` hoje para com "`species` and `season` cannot be combined
  yet". A restrição sai: os dados longos ganham as duas colunas.
- A unidade de observação passa a ser sítio × espécie × temporada. A
  numeração segue a dos dois modelos: espécie dentro de sítio, temporada
  dentro de sítio-espécie.
- As regras de temporada do `fp_occu_dyn()` valem sem mudança: datas são
  preenchidas no passo do menor intervalo, e sítio-temporadas sem dados
  contribuem só com a transição.
- As covariáveis de temporada (`season_covs`) valem para `col`, `ext`,
  `det` e `fp`, como no `fp_occu_dyn()`.

## 2. Verossimilhança

- Para cada sítio e espécie há uma cadeia de Markov de dois estados ao
  longo das temporadas. O forward é o do `fp_occu_dyn.stan`, escrito à mão
  com transições por sítio-temporada.
- As emissões de cada sítio-espécie-temporada são as do `fp_occu_ms.stan`,
  já em `src/stan/fp_emissions.stanfunctions`.
- As cadeias de espécies diferentes são independentes dados os parâmetros.
  O `reduce_sum` corre sobre sítio-espécies.
- Verificações de equivalência: com uma temporada, log-densidade igual à
  do `fp_occu_ms()`; com uma espécie e sem hierarquia, igual à do
  `fp_occu_dyn()`. Tolerância de ~1e-12, como nos dois modelos.

## 3. Hierarquia e priors

- `psi1`, `col` e `ext`: todos os coeficientes por espécie, cada um
  sorteado de uma Normal da comunidade (média e desvio). É o que o
  `fp_occu_ms()` faz com `occ`.
- Sem correlação entre espécies nem entre os três processos (sem LKJ), como
  ficou decidido para o `fp_occu_ms()` em 02/11/2026.
- Parametrização não centrada por padrão, com `centered = "auto"` como no
  `fp_occu_ms()`.
- Priors: os `intercept_sd` e `slope_sd` gerais de `fp_priors()`, como no
  `fp_occu_dyn()`, e os mesmos desvios da comunidade do `fp_occu_ms()`.
  Nenhum prior novo, a menos que o protótipo mostre necessidade.

## 4. Fora do escopo da primeira versão

- `markov` (dependência entre ocasiões dentro da temporada) e `random_det`:
  o `fp_occu_ms()` não tem nenhum dos dois.
- Aumento de dados para espécies nunca detectadas: a lista de espécies
  continua fixa.
- Correlação entre espécies (JSDM): continua pelo `fp_state_draws()` e por
  pacotes externos.
- `fp_calibrate()` com desenhos multiespécies dinâmicos.

## 5. Saídas

- Nomes por espécie: `psi1_*[sp]`, `col_*[sp]`, `ext_*[sp]`, e as médias e
  desvios da comunidade. Os nomes são fixados antes do primeiro release que
  os contenha.
- `fp_sites()`: uma linha por sítio × espécie × temporada, com FFBS por
  sítio-espécie (o `.dyn_ffbs()` do `fp_occu_dyn()`).
- `fp_richness()`: riqueza por sítio-temporada, a partir dos estados
  conjuntos do FFBS.
- `fp_ppc()` e `simulate()`; simulador `simulate_fp_ms_dyn()`.
- Quantidades derivadas por espécie e temporada (`psi_mean`, `turnover`).
  Elas crescem com espécies × temporadas no `as_draws_df()`, então a forma
  de guardá-las é uma das perguntas do fim.

## 6. Custo esperado e protótipo

O custo é a dúvida principal. Os números abaixo são medidos. As projeções
são inferência minha, e o protótipo serve para confirmá-las.

- Medido (vinheta `multispecies`): `fp_occu_ms()` com 100 sítios e 10
  ocasiões levou mediana de 4,3 h com 20 espécies e 7,8 h com 50, com as
  quatro cadeias em sequência num núcleo. No desenho da curiango com 20
  espécies (1753 sítio-noites), um ajuste levou 9,5 h com 8 threads por
  cadeia.
- Medido (`roadmap-v2.md`): no `fp_occu_dyn()`, a observação domina o
  custo e o forward acrescenta pouco. A curiango completa levou 35 min em 8
  núcleos.
- Projeção: o custo deve crescer com o total de ocasiões × espécies, e não
  com o número de temporadas em si. Um estudo de 20 espécies com o tamanho
  da curiango custaria então pelo menos as 9,5 h do `fp_occu_ms()`, mais o
  que a hierarquia de `col` e `ext` piorar a geometria. Isso põe todo ajuste
  real acima de 2 h, logo na AWS.

Protótipo em `dev/ms-dyn/`, fora do pacote:

1. Stan único juntando os dois modelos, só com intercepto em `psi1`, `col`
   e `ext`.
2. As duas verificações de equivalência da seção 2.
3. Tempo por gradiente e ESS por hora em dois desenhos: 12 espécies × 80
   sítios × 5 temporadas × 8 ocasiões, e 20 espécies no desenho da
   curiango. O primeiro roda no Mac. O segundo vai para a AWS, com o custo
   confirmado antes.
4. Recuperação num cenário com uma espécie rara: a hierarquia precisa
   segurar colonização e extinção de espécies com poucas detecções e
   falsos positivos.

Critério de continuação, a decidir com o Diogo antes de rodar: por exemplo,
tempo por ajuste no desenho pequeno até 2× o do `fp_occu_ms()` equivalente.

## 7. Divisão em PRs (se o protótipo passar)

1. `fp_data()` com espécie e temporada; Stan com intercepto; equivalências;
   função interna.
2. Fórmulas `psi1`, `col` e `ext` por espécie; nomes; `print()`,
   `summary()` e `as_draws_df()`; exportada como experimental.
3. FFBS, `fp_sites()`, `fp_richness()`, `fp_ppc()`, `simulate()` e
   `simulate_fp_ms_dyn()`.
4. Opções de observação do `fp_occu_ms()` (`by_species`, `random_fp`,
   `fp_group`, `random_ver`), com testes de log_lik R contra Stan.
5. Validação na AWS (recuperação, espécie rara, SBC) e vinheta.

## 8. Riscos

- Custo: se o protótipo passar muito do `fp_occu_ms()`, o modelo fica só
  para conjuntos pequenos ou exige outra estratégia de amostragem.
- Identificação: com poucas temporadas e espécies raras, colonização e
  extinção por espécie podem depender quase só da comunidade. O
  `fp_occu_dyn()` identificou bem com p11 = 0,6 sem verificação, mas o
  desenho não testou p11 baixo.
- Dados reais: não há conjunto multiespécies multiestação pronto. O FrogNet
  (7 sítios, 2021–2025) é candidato depois do depósito, mas 7 sítios é
  pouco para estimar desvios da comunidade de colonização e extinção.

## Perguntas (decididas em 03/12/2026 pela opção proposta)

1. **Nome.** Função nova `fp_occu_ms_dyn()` (proposta) ou `fp_occu_ms()`
   ganhando `psi1`/`col`/`ext` quando os dados têm temporada?
2. **Coeficientes por espécie.** Todos os coeficientes de `psi1`, `col` e
   `ext` por espécie (proposta), ou declives comuns à comunidade com
   interceptos por espécie, que é mais barato?
3. **Quantidades derivadas.** `psi_mean` e `turnover` por espécie e
   temporada no Stan (proposta, com aviso quando passar de ~2000 colunas),
   ou calculadas em R sob demanda?
4. **Dados reais.** Há um conjunto multiespécies multiestação em vista? A
   resposta define o desenho do protótipo e a urgência.
5. **Protótipo.** Rodar o desenho pequeno no Mac agora e o da curiango na
   AWS depois de você aprovar o custo (proposta)?
