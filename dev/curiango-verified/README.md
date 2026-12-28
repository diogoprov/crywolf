# Como o conjunto teste do curiango foi selecionado (reconstrução de 19/11/2026)

O script original de seleção não existe mais. Esta reconstrução junta o
relato da Liliana em áudio (19/11/2026) ao que os dados mostram. O script é `reconstruct.R`.

## O que a Liliana descreveu

1. Sorteou ao acaso 30% de todas as gravações e dividiu-as em seis pastas de
   5% cada.
2. Na pasta 1, filtrou os meses 7 a 11 e as horas 18 a 3 (mais atividade do
   curiango esperada) e tirou daí cerca de 1% do total: 258 gravações.
3. Na pasta 2, repetiu o mesmo filtro.
4. Nas pastas 3 a 6, rodou o BirdNET original e usou as detecções para
   completar o conjunto. Priorizou os sítios que ainda estavam abaixo da
   proporção do esforço. Ela lembra principalmente de Arara e Mimosa. O
   processo foi iterativo e não foi documentado em detalhe.

Ela guardou um diário de anotações e os outputs.

## O que os dados mostram

O conjunto teste tem 1.199 gravações de um minuto, de 97.806 (1,23%).
Todas casam com `curiango$minutes`.

**A seleção dependeu do BirdNET.** O BirdNET detectou algo em 23% das
gravações verificadas, contra 7,3% de todas as gravações. Pelo classificador
custom no limiar de 0,4, são 14,3% contra 1,8%. A prevalência do canto no
conjunto teste é de 21,4%.

**O peso do BirdNET variou entre sítios.** No modelo logístico de seleção,
a interação sítio × detecção pelo BirdNET é forte (LRT 173, 6 gl). O
enriquecimento foi maior em BEP, UEM e BAI. Em Mimosa não houve
enriquecimento: lá a fração de gravações com BirdNET > 0 entre as
verificadas (8%) é quase a da população (6,5%). Isso contradiz a lembrança
de que Mimosa foi completada pelo BirdNET. É minha inferência a partir dos
dados, e não dá para conferir sem os outputs dela.

**A janela de meses não bate com o relato.** Só 19,5% das verificadas caem
na janela descrita (meses 7 a 11, horas 18 a 3). Entre as gravações sem
detecção do BirdNET, a fração amostrada fica perto de 1,6% de agosto a
janeiro e de 0,4% a 0,65% de fevereiro a julho, julho incluído. A janela
efetiva parece ser de agosto a janeiro, não de julho a novembro.

**A janela de horas também não bate.** As horas 18 a 22 têm a maior fração
amostrada. A hora 23 tem uma das menores, embora esteja dentro da janela
descrita. As horas 0 a 5 ficam no meio.

Uma hipótese é uma diferença de fuso ou de convenção de horário entre os
nomes dos arquivos e `time`. Não verifiquei.

**O resíduo do classificador custom.** O escore do custom ainda prediz a
seleção depois de controlar mês, hora, sítio e escore do BirdNET (LRT 89, 2
gl). Ou o BirdNET usado na seleção não é o mesmo do depósito (outra versão,
outro limiar mínimo, outra janela de análise), ou houve outro critério não
lembrado. Portanto a seleção não é explicada só pelas covariáveis do
depósito.

## Consequências

As métricas calculadas sem peso descrevem o conjunto enriquecido, não a
população de gravações. Com pesos de Hájek aproximados (inverso da
probabilidade de seleção estimada pelo modelo, com sítio × BirdNET):

| | sem peso | com peso |
|---|---|---|
| prevalência do canto | 0,214 | 0,059 |
| precisão do custom ≥ 0,1 | 0,34 | 0,10 |
| precisão do custom ≥ 0,4 | 0,98 | 0,94 |
| sensibilidade do custom ≥ 0,4 | 0,65 | 0,60 |
| sensibilidade do custom ≥ 0,95 | 0,10 | 0,03 |
| precisão do BirdNET ≥ 0,1 | 0,85 | 0,74 |
| sensibilidade do BirdNET ≥ 0,1 | 0,92 | 0,81 |

Os pesos vão de 2 a cerca de 2.000. O tamanho efetivo de Kish é de 511 em
1.199.

São números aproximados. Eles dependem de a seleção ser ignorável dadas as
covariáveis do modelo, e o resíduo do custom mostra que ela não é por
completo.

Para o crywolf, o conjunto teste entra como método verificado do desenho de
múltiplos métodos (`fp_data(verified = )`). O modelo supõe que as ocasiões
verificadas não foram escolhidas pelo resultado do detector automático.
Aqui foram escolhidas em parte pelo BirdNET, que se correlaciona com a
presença real. Isso pode enviesar a detecção do método verificado e, por
ela, a separação entre verdadeiros e falsos positivos. A direção e o tamanho
do efeito sobre ψ não foram simulados.

A documentação do `curiango` diz que o conjunto teste foi "chosen in
proportion to the number of recordings at each site". Isso descreve só a
primeira etapa e precisa ser corrigido.

Se as métricas e os limiares de máximo F1 do artigo de Piatti et al. (2026)
foram calculados sem peso nesse conjunto, eles refletem o conjunto
enriquecido. Isso é inferência minha; não conferi como o artigo calculou.

## O que permitiria uma reconstrução exata

Pedir à Liliana:

1. As listas de arquivos das seis pastas de 5%. Elas dão a primeira etapa,
   que é aleatória e tem probabilidade conhecida (5% por pasta).
2. Os outputs do BirdNET das pastas 3 a 6, com versão e parâmetros.
3. As entradas do diário com as contagens por sítio a cada rodada e a regra
   de parada.
4. Qual pasta originou cada gravação verificada, se o diário ou os nomes
   das pastas permitirem.

Com 1 e 2, a probabilidade de inclusão de cada gravação passa a ser
calculável por etapa, sem modelo.

## Atualização: conjuntos de teste recuperados (19/11/2026)

A sessão do sheepdog reconstruiu os conjuntos a partir das pastas que a
Liliana guardou no NAS (`Cjto-Teste_01` a `_03`, com as saídas do BirdNET,
do custom e `Evaluation/`). O registro está em sheepdog
`dev/fase2/PLANO-v1-markov.md` e o script em
`dev/fase2/curiango_conjuntos_teste.R` (diogoprov/sheepdog#156, sem merge).
Os números abaixo são os que a sessão do sheepdog relatou; não os refiz aqui.

- ct01 e ct02 (477 e 483 verificadas) são o sorteio. Dados ano-mês, hora e
  sítio, os escores quase não predizem a inclusão (LRT 5,3, 2 gl, p = 0,07).
  A seleção desses 960 é ignorável dadas as covariáveis do depósito.
  Prevalência de Hájek 0,026 (0,045 sem peso); Kish 494 de 960.
- ct03 é a complementação pelo BirdNET. Sem as duas gravações que também
  estão em ct01 ou ct02, são 239 gravações, 214 positivas, cerca de 40 por
  sítio e nenhuma de Mimosa. Sua probabilidade de inclusão não é
  recuperável. O total é de 257 positivos.
- A rodada do BirdNET usada na seleção é a `03_output_Birdnet-Clima_noite`
  (NAS; sheepdog `dev/fase2/curiango_rodada_clima.R`, commit b27603d). Ela
  cobre os 97.806 minutos e é idêntica às pastas ct01–ct03 em 100% dos
  arquivos. O `conf_birdnet` do depósito vem de outra rodada (difere em 3% dos
  minutos, correlação 0,90). Isso confirma a hipótese de duas rodadas e
  explica o resíduo do custom acima (LRT 89).
- No ct03, 220 das 239 têm detecção na rodada Clima_noite, e a escolha sobe
  com o score (0,5% entre 0,1 e 0,2; 7,9% acima de 0,7). As outras 19 são de
  BEP, com custom entre 0,10 e 0,75: a cota de BEP parece ter sido
  completada pelo custom. Não há escolhas nos meses mais cobertos pelo
  sorteio, e 110 das 239 são de junho/2024.
- Dados o score Clima_noite, sítio, ano-mês e hora, o BirdNET do depósito
  quase não acrescenta (LRT 3,8), e o custom acrescenta (LRT 73). Com os dois
  scores, as variáveis de seleção parecem todas observadas, e π aproximadas
  passam a ser possíveis também para o ct03. Não dá para testar se a escolha
  dependeu ainda do estado real, porque y só existe nas escolhidas.

Consequências para o crywolf:

- O Hájek de 0,059 acima mistura o sorteio com a complementação e fica
  superado pela estimativa de 0,026, que usa só o sorteio.
- Para `fp_data(verified = )`, só ct01 + ct02 satisfazem a suposição de que
  as ocasiões verificadas não foram escolhidas pelo detector. Com eles há só
  43 positivos.
- O ct03 pode entrar com π estimadas (score Clima_noite + custom + sítio +
  ano-mês + hora), como camada não probabilística ou só como sensibilidade.
  **Decidido pelo Diogo em 19/11/2026: o ct03 entra com π estimadas.** A
  rodada Clima_noite não está no depósito e precisa entrar nele ou no
  compêndio para que as π sejam reprodutíveis.
- A doc do `?curiango` deve descrever as duas etapas.

## Decisão revista (19/11/2026, noite)

O teste da sessão do sheepdog mostrou que o ct03 tem mais positivos que o
ct01+ct02 com os mesmos scores (LRT 27,8 com a rodada Clima_noite; 50 com os
scores do depósito, conferido aqui). A Liliana disse que "provavelmente"
ouvia ou olhava o espectrograma antes de incluir um arquivo no ct03, e que
anotou os três conjuntos com o mesmo critério. A decisão do Diogo passou a
ser: estágio verificado só com ct01+ct02, com as π do sorteio, e o ct03 como
checagem externa. O `?curiango` do PR #50 já recomenda deixar o set 3 fora.
