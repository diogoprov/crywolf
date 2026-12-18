# Ressubmissão à RSEC: instruções para a sessão local

Manuscrito: "Verifying more is not enough when false positives strongly track the environmental gradient in occupancy models" (Provete, Rhinehart, Piatti & Sugai).

## Contexto

- **15/12/2026:** *desk rejection* na MEE (MEE-26-12-1223). O motivo foi um "incremental advance", não um problema de método: o editor escreveu "scientifically sound".
- **Decisão do grupo:** ressubmeter à **Remote Sensing in Ecology and Conservation (RSEC)** como **Original Research Article**.
- **Fonte das normas:** "Remote_Sensing_in_Ecology_and_Conservation_Author_Guidelines.pdf", na pasta Downloads.
- **Arquivos auditados** (versão anonimizada enviada à MEE): `01_Main_text_anonymised.docx`, `02_Title_page.docx`, `03_Appendix_S1.docx` e `04_Cover_letter.docx`.
- **Contagens:** feitas com python-docx, por parágrafo. Os títulos de seção não entram. Legendas e tabelas foram contadas à parte.

## Tarefas para a sessão local, em ordem

1. Cortar Métodos e Resultados até o texto principal ficar abaixo de 5000 palavras, movendo o detalhe para o Appendix S1 (seção "Plano de corte" abaixo). Fazer isso no repositório para manter o histórico.
2. Editar o Appendix S1: criar as seções S1.7, S1.8 e S1.9 e atualizar o parágrafo de abertura.
3. Aplicar os ajustes de formato e de seções da tabela "O que falta".
4. Atualizar a página de rosto: running head e contagem de palavras.
5. Fechar a cover letter da RSEC (rascunho no fim deste arquivo).
6. Recontar tudo e conferir as citações: cada referência removida do texto principal precisa continuar citada em outro lugar, ou sair da lista.

## Normas da RSEC relevantes (Original Research Article)

- **Texto principal:** até **5000 palavras**, sem contar agradecimentos, referências e legendas de figuras e tabelas. A revista pode pedir a redução antes de mandar para avaliação.
- **Resumo:** até **300 palavras**, em texto corrido. Deve cobrir contexto, abordagem, resultados e implicações, inclusive para manejo ou política, se couber.
- **Palavras-chave:** **4 a 6**.
- **Running title:** até **45 caracteres**.
- **Página de rosto:** contagem de palavras por parte (resumo, texto principal, agradecimentos, referências, tabelas e legendas) e número de tabelas e figuras.
- **Formato:** espaço duplo e numeração de linhas contínua.
- **Seções:** Introduction, Materials and Methods, Results, Discussion, Acknowledgements (com financiadores e números de processo), Data accessibility, Literature cited, Figure legends, Tables, Figures.
- **Contribuição dos autores:** logo após os Agradecimentos. A declaração de inclusão é opcional.
- **Declaração de IA:** obrigatória em dois lugares, **nos Métodos** e numa **"Declaration of AI Use" logo após os Agradecimentos** (ferramenta, versão e finalidade). Código gerado com IA precisa ser publicado com testes unitários e dados de demonstração.
- **Conflito de interesses:** declarar na cover letter, no manuscrito (junto aos Agradecimentos) e no sistema de submissão.
- **Gravadores e privacidade:** quem usa gravadores que podem captar pessoas deve incluir uma declaração de uso socialmente responsável. As normas citam Sandbrook et al. 2021.
- **Figuras:** mínimo de 600 dpi. Gráficos de preferência em EPS ou PDF, com as fontes embutidas.
- **Avaliação:** anônima só do lado dos revisores (*single-anonymized*). Não é preciso anonimizar o texto.
- **Preprint:** bioRxiv é aceito.
- **Referências:** qualquer estilo consistente; a revista aplica Harvard na produção. Artigos online levam DOI.
- **Cover letter:** endereçada ao Editor-in-Chief, com os principais achados, a novidade e o encaixe no escopo. Deve dizer se há imagem de capa e declarar os conflitos.
- **Na submissão:** confirmar que aceita pagar a APC. O valor não aparece nas normas.
- **Resumo traduzido (opcional):** pode ser em português. É publicado só online e sem revisão de texto.
- **Resumo gráfico:** pedido só na revisão (menos de 150 palavras, mais uma imagem).

## Contagem atual de palavras (versão MEE)

| Seção | Palavras | Limite RSEC |
|---|---|---|
| Resumo | 350 | 300 |
| Palavras-chave | 8 termos | 4–6 |
| Introdução | 984 | |
| Material e Métodos | 3057 | |
| Resultados | 1905 | |
| Discussão | 1629 | |
| **Texto principal (Introdução a Discussão)** | **7575** | **5000** |
| Legendas (Figuras 1–7 e Tabela 1) | 858 | não contam |
| Corpo da Tabela 1 | 220 | provavelmente não conta |
| AI use disclosure (texto + tabela) | 367 + 167 | não está claro; vai para depois dos Agradecimentos |
| Referências | 1007 | não contam |
| Appendix S1 | cerca de 5200 | sem limite |

Faltam cortar **cerca de 2575 palavras** do texto principal.

## O que já está OK

- Numeração de linhas contínua no texto principal (`lnNumType restart="continuous"`).
- Data availability statement com o DOI do Zenodo (fpcalib 0.5.0, doi:10.5281/zenodo.25107066).
- Contribuição dos autores em CRediT. A revista sugere outro formato, mas não o exige.
- Conflito de interesses declarado na página de rosto.
- Agradecimentos com os números dos processos da FUNDECT.
- O conteúdo da declaração de IA (framework AIdIT) cobre o que a RSEC pede. Só a posição precisa mudar.
- O código tem testes e CI (crywolf), como a revista exige para código feito com IA.
- Preprint no bioRxiv.

## O que falta

| Item | Situação atual | Norma | Ajuste |
|---|---|---|---|
| Texto principal | 7575 palavras | 5000 | Cortar cerca de 2575 (ver "Plano de corte") |
| Resumo | 350 palavras, em 4 parágrafos numerados (formato MEE) | Até 300, texto corrido | Cortar cerca de 50 e tirar a numeração |
| Palavras-chave | 8 | 4–6 | Cortar 2 ou mais |
| Running head | "What to do when false positives track the gradient" (50 caracteres) | Até 45 | Por exemplo, "Verifying more is not enough" (28) |
| Espaçamento | 1,5 (`w:line="360"`) | Duplo | Mudar para duplo (`w:line="480"`) |
| Página de rosto | Sem contagem de palavras | Contagem por parte + número de tabelas e figuras | Acrescentar |
| Declaração de IA | Seção "AI use disclosure" depois da Discussão | Nos Métodos **e** depois dos Agradecimentos | Mover a seção para depois dos Agradecimentos e pôr uma frase nos Métodos |
| Gravadores e privacidade | Nenhuma frase no texto | Obrigatória para gravadores | Uma frase na seção do curiango, por exemplo sobre o descarte ou a ausência de vozes humanas. Confirmar com Liliana |
| Anonimização | Links para `anonymous.4open.science/r/fpcalib-15BC` e texto anonimizado | Avaliação anônima só do lado dos revisores | Trocar pelo GitHub e pelo DOI do Zenodo. Juntar a página de rosto ao manuscrito, se quiser |
| Título de seção | "Material and Methods" | "Materials and Methods" | Renomear |
| Cover letter | Versão da MEE | Endereçada ao Editor-in-Chief, com imagem de capa e conflitos | Usar o rascunho no fim deste arquivo |

## Plano de corte

As metas por seção, sem mexer na Introdução nem na Discussão:

- Métodos: de 3057 para cerca de 1450.
- Resultados: de 1905 para cerca de 900.
- Total do texto principal: cerca de 4960.

O rascunho que preparei nesta sessão (anexo abaixo) tem **1493 + 965 = 2458** palavras de Métodos e Resultados. Com ele, o texto principal fica em **cerca de 5070, ainda uns 70 acima do limite**. Falta cortar mais cerca de 100 palavras, de preferência nos Métodos (o parágrafo dos modelos de taxa de falso positivo é o mais longo) ou alguns trechos da Discussão.

Não renumerar as seções que já existem no Appendix S1 (S1.0–S1.6), porque a Discussão cita várias delas. As seções novas entram no final.

### O que sai do texto principal e para onde vai

**Novo S1.7 "Model, simulation, and analysis details"** (vem dos Métodos):
- O modelo de observation confirmation inteiro: definições de s~1~ e s~0~, a expressão de p~11~, as equações de t~ik~ e f~ik~, e a frase "Because the checked occasions identify s~0~ directly, this design needs no verified units".
- A frase sobre o parâmetro *b* do modelo de múltiplos estados de detecção de Chambert et al. (2015), que não aparece no modelo.
- O parágrafo sobre os modelos de detecção nas simulações e no exemplo empírico: inclinações de p~11~ em duas covariáveis acústicas com valor verdadeiro zero, occuFP com p~11~ constante, ausência de efeito de gravador.
- A lista completa de priors: Normal(0, 1,5) nos interceptos; Normal(0, 2,5) nas inclinações, incluindo γFP; Normal(2, 1,5) truncada em zero no gap; half-Normal(0, 2) no desvio-padrão do gravador; half-Normal(0, 1) em σFP.
- Os detalhes do experimento de covariáveis: o controle positivo e o proxy ajustados aos primeiros 100 datasets regenerados das sementes, em comparações pareadas; o "practical fix" em 100 datasets novos; as duas condições com *w* = *x* e 30% de sítios verificados.
- Os detalhes do experimento de intensidade: p~10~ = 0,05 e 30% verificados; a taxa marginal de falso positivo sobe de 0,051 para 0,100.
- Os detalhes da observation confirmation: cerca de 300 a 1800 das 6000 ocasiões; 30% de sítios equivalem a cerca de 270 ocasiões verificadas; 8200 ajustes em 38 condições; o modelo que ignora falsos positivos ajustado em cor(w, x) = 1,0.
- O protocolo do experimento de checks: 17 condições; o custo do "practical fix" nas 9 condições homogêneas; LOOCV nas homogêneas e em 4 estruturadas; PPC; o efeito aleatório de sítio nas 4 não estruturadas e nas 4 estruturadas, com 2000 + 2000 iterações por causa do R̂.

**Novo S1.8 "Additional results of the main simulation"** (vem dos Resultados):
- O viés do efeito ambiental sob heterogeneidade não estruturada: +0,04 a +0,08 na taxa menor e +0,18 a +0,19 na maior.
- O RMSE sob confusão estruturada: de 0,14–0,17 para 0,40–0,92.
- A comparação com o occuFP: viés da taxa de falso positivo de cerca de −0,08; cobertura do efeito ambiental de 0,76 (não estruturado) e 0,04 (estruturado); cobertura da taxa de 2%, contra 0 do modelo bayesiano.
- O occuFP com W = *x*: cobertura de 0,44–0,63 e 0,07–0,46, e de 0,94 e 0,97 quando *w* = *x*.
- Os detalhes do proxy: redução do viés de 17–37%; o viés cai com a verificação, de +0,77 com 10% para +0,52 com 90% na taxa maior, contra +0,93 para +0,81 no modelo de taxa constante.
- Os detalhes da intensidade: em γFP = 1,0 a cobertura cai de 0,92 para 0,76 e 0,63; o occuFP fica em 0,94–0,96 sob confusão fraca e 0,02 na mais forte; a taxa de falso positivo se degrada antes (cobertura de 0,50 em γFP = 0,5 e cor = 1,0, contra 0,95 do efeito ambiental); a condição que repete o bloco principal com datasets novos dá 0,13 e +0,42, contra 0,11 e +0,42.

**Novo S1.9 "The nightjar data"** (vem dos Métodos e dos Resultados):
- A amostragem de 15 em 15 minutos.
- A seleção em dois estágios dos 1199 áudios: 960 aleatórios, com a espécie presente em 43; mais 239 escolhidos pelos scores do BirdNET e provavelmente depois de ouvir, com a espécie em 214. Incluir a justificativa de usar só o estágio aleatório na análise principal.
- A sensibilidade com os 1199 áudios: efeito da temperatura em 0,2 de 0,16 (0,05 a 0,28); a taxa de falso positivo quase igual; a taxa de detecção verificada de 0,54–0,74, contra 0,16–0,32.
- No limiar 0,4, a taxa de falso positivo cai com a umidade (−0,38, de −0,50 a −0,25), e os efeitos sobre o uso noturno quase não mudam.
- A ressalva de que o que sobra pode vir de variáveis não modeladas ou da detecção verdadeira, que esses dados não separam.
- Os diagnósticos do curiango já estão em S1.6. Basta remover dos Resultados.

**Sai sem precisar ir para o apêndice** (já está em S1.1, S1.3, S1.5 ou S1.6):
- A subseção "Sampling behaviour" dos Resultados. Ela vira uma frase em "Model fitting" remetendo a S1.6.
- Os números detalhados do efeito aleatório de sítio: R̂, ESS, larguras e preferências da LOOCV contra o "practical fix". Estão em S1.3.
- Os detalhes de LOOCV e PPC. Estão em S1.5.
- A frase dos Métodos sobre a equivalência entre crywolf e Stan (2 × 10⁻¹²) fica curta no texto principal. Se quiser o detalhe das "sete condições", ele vai para S1.6.

**No Appendix S1, atualizar também:**
- O parágrafo de abertura, que hoje diz que todos os resultados vêm das simulações dos Métodos, exceto os de S1.4. Mencionar S1.7–S1.9.
- O apêndice não tem lista própria de referências. Se uma citação sair do texto principal e continuar só no apêndice, decidir se ela fica na lista do texto principal.

### Cuidados

- Conferir se a Discussão cita algum número que saiu dos Resultados (por exemplo, os do proxy ou do occuFP) e apontar para S1.8.
- Conferir as citações. O rascunho manteve todas as dos Métodos, inclusive Nichols et al. 2008, que foi para a frase sobre "nightly use".
- Os números de cobertura da vinheta `calibration.Rmd` do crywolf (0,08–0,20, compêndio v0.1.0) não batem com o manuscrito (cobertura de 0,05 sob confusão estruturada). Vale atualizar a vinheta depois.

## Rascunho da cover letter para a RSEC

Pendências:
- o DOI do bioRxiv;
- manter ou não a menção à MEE;
- dizer se haverá imagem de capa.

> [Date]
>
> Dear Editor-in-Chief,
>
> We are pleased to submit our manuscript entitled "Verifying more is not enough when false positives strongly track the environmental gradient in occupancy models", by Diogo B. Provete, Tessa Rhinehart, Liliana Piatti, and Larissa S. M. Sugai, for consideration as an Original Research Article in Remote Sensing in Ecology and Conservation.
>
> Automated classifiers have made passive acoustic monitoring feasible at large spatial and temporal scales, but the thresholds that turn their confidence scores into detections introduce false positives. False-positive occupancy models correct for them by combining classifier detections with recordings verified at a subset of sites, and they usually assume a single false-positive rate for all sites. However, classifiers tend to confuse the target species with sounds whose frequency changes along the same environmental gradients that determine occupancy. As a result, this assumption is probably violated in many acoustic surveys, and it is unclear whether verification still allows valid inference on how occupancy responds to the environment.
>
> Here, we used a simulation study to ask when this correction remains valid. A constant-rate model returned calibrated intervals when false positives were homogeneous or weakly tied to the occupancy gradient. However, when false positives strongly tracked that gradient, it attenuated or even reversed the environmental relationship, with narrow intervals that rarely contained the true value, and verifying more sites did not improve it. Modelling the false-positive rate on the confusing gradient restored calibration, and modelling it on the occupancy covariate recovered part of it at almost no cost when false positives were homogeneous. Leave-one-site-out cross-validation detected strong structured confusion. Finally, using passive acoustic data on the Common Pauraque, we showed that false positives that rose with temperature at a low classifier threshold seem to explain part of a sign change in the relationship between nightly use and temperature.
>
> We believe the manuscript fits the aims and scope of the journal because it shows when the statistical correction that turns sensor detections into ecological inference fails, and what monitoring programmes can do about it. The answer bears directly on how verification effort, usually the most expensive step of an acoustic survey, should be allocated. From these results, we propose a workflow in which verified recordings are drawn at random, the false-positive process is modelled with the occupancy covariates and any measured correlate of the confusion, competing models are compared by cross-validation, and the design is checked by simulation before data collection. This workflow is implemented in the open-source R package crywolf, and a research compendium reproduces every analysis and figure (fpcalib v0.5.0; https://doi.org/10.5281/zenodo.25107066). The manuscript is also available as a preprint on bioRxiv [DOI DO PREPRINT].
>
> This manuscript has not been published and is not under consideration elsewhere, and all authors approved its submission. It was previously submitted to Methods in Ecology and Evolution, where it was declined without review on the grounds of editorial priorities, not of scientific soundness [OPCIONAL: manter ou remover]. The use of AI tools is disclosed in the Methods and in a Declaration of AI Use after the Acknowledgements. We declare no conflict of interest. We [have / have not] submitted a potential cover image.
>
> Thank you for considering our work.
>
> Sincerely,
>
> Diogo B. Provete, on behalf of all authors
> Instituto de Biociências, Universidade Federal de Mato Grosso do Sul, Campo Grande, Mato Grosso do Sul, 79002-970, Brazil
> diogo.provete@ufms.br

## Anexo: rascunho enxuto de Métodos e Resultados (proposta, não aplicada)

Proposta escrita nesta sessão, em Markdown do pandoc, a partir da versão MEE. Não foi aplicada a nenhum .docx.

- Os marcadores `{{T1}}` e `{{F1}}`–`{{F7}}` indicam onde ficam a Tabela 1 e as Figuras 1–7 com suas legendas, que não mudam.
- O rascunho tem **2458 palavras** (Métodos 1493, Resultados 965). Ainda falta cortar cerca de 100 (ver "Plano de corte").
- Confira todos os números contra a versão atual do manuscrito antes de usar.

````markdown
# **Material and Methods**

## **Overview of the simulation experiments**

We ran five simulation experiments (Table 1). The main experiment asked whether the constant-rate model stays calibrated when false positives are homogeneous, vary among sites at random, or rise along a gradient correlated with the occupancy covariate, and whether verifying recordings at more sites restores the environmental effect in the last case. The covariate experiment asked whether modelling the false-positive rate on a site-level covariate restores that effect, and the intensity experiment asked how strong the confusion must be, and how closely its gradient must track the occupancy covariate, before the constant-rate model fails. The checks experiment asked whether the remedies cost precision when they are not needed and whether the data reveal the need for them. The observation-confirmation experiment asked whether the failure depends on the verification design, not which design is preferable. Finally, we applied the model to passive acoustic monitoring data on a nightjar.

{{T1}}

## **The false-positive occupancy models**

We used the multiple-methods variant of the site-confirmation design (Chambert et al. 2015), a development of Miller et al. (2011) that estimates occupancy from the detections of two observation processes (Figure 1). The occupancy probability ψ~i~ of each unit *i* follows logit(ψ~i~) = β0 + **β1**·**x~i~**, where **x~i~** is the vector of occupancy covariates and **β1** the vector of their coefficients, and the latent state follows z~i~ \~ Bernoulli(ψ~i~). The unit is the site in the simulations and the site-night in the empirical example, where occupancy means nightly use (Nichols et al. 2008; Amundson et al. 2014). An automated occasion *j*, the classifier applied to the passive recordings, yields a detection with the true-positive probability p~11~ if the unit is occupied and with the false-positive probability p~10~ if it is not:

y~ij~ \| z~i~ \~ Bernoulli(z~i~·p~11,ij~ + (1 − z~i~)·p~10,i~).

A verified occasion *k*, a recording reviewed by a listener at a subset of units, is assumed certain, so that it yields a detection with probability r~11~ if the unit is occupied and never if it is not, v~ik~ \| z~i~ \~ Bernoulli(z~i~·r~11~). Because no verified detection arises at an unoccupied unit, the verified process anchors p~10~. The listener annotates recordings drawn independently of the classifier output, which is the defining property of site confirmation (Chambert et al. 2015). The observation-confirmation design, in which a listener checks every observation in a random subset of automated occasions, is described in Appendix S1 (Section S1.7).

The constant-rate model assumes logit(p~10~) = α0 − Δ, where α0 is the intercept of logit(p~11~) and Δ \> 0 is a gap described under Model fitting. The covariate model lets the rate vary along a site-level covariate W~i~,

logit(p~10,i~) = α0 − Δ + γFP·W~i~,

and reduces to the constant-rate model when γFP = 0. We used three choices of W: (i) the confusing gradient itself (W = *w*), a positive control in which γFP has a known true value of 1.5; (ii) the occupancy covariate (W = *x*), which we call the "practical fix," as *x* is often the only candidate variable a user measures; and (iii) a noisy proxy of the confusing gradient, W = 0.7w + 0.71ε, with ε independent of *x*. The site random-effect model lets the rate vary among units at random, logit(p~10,i~) = α0 − Δ + e~i~, with e~i~ \~ Normal(0, σFP). The positive control separates two explanations. If it recovers the environmental effect on the same datasets on which the constant-rate model fails, the failure comes from the assumption of a constant rate, not from the multiple-methods correction itself. The models of true detection are described in Appendix S1 (Section S1.7).

## **Model fitting**

We fitted the model by Hamiltonian Monte Carlo in Stan (Carpenter et al. 2017), through cmdstanr v. 0.9.0.9002 (Gabry and Češnovar 2023) and CmdStan v. 2.39--2.40 in R v. 4.6.1 (R Core Team 2024), with the latent state z~i~ summed out of the likelihood, which is then the one maximized by occuFP. To prevent label switching, in which p~11~ and p~10~ exchange their roles (Royle and Link 2006), we constrained the true-positive rate to exceed the false-positive rate through the gap Δ. We used weakly informative priors, checked by prior predictive simulation (Appendix S1, Section S1.7), and four chains with 1,000 warm-up and 1,000 sampling iterations and a target acceptance rate of 0.95. We assessed convergence with the potential scale reduction factor ($\widehat{R}$ \< 1.01), the effective sample size (ESS), and the number of divergent transitions, and report the diagnostics of every fit in Appendix S1 (Section S1.6). Both designs are implemented in the R package crywolf, whose log density agreed with that of the Stan programs of the compendium to within 2 × 10⁻¹² at every posterior draw (Appendix S1, Section S1.6).

{{F1}}

## **Data simulation**

Each dataset had 300 sites with 20 automated occasions each, and each verified site contributed three verified occasions. The occupancy covariate *x~i~* was drawn from a Normal distribution and standardized, and true occupancy followed logit(ψ~i~) = β~0~ + β~1~x~i~, with β~0~ = 0 and an environmental effect β~1~ = −0.8. True detections occurred at occupied sites with p~11~ = 0.6. We simulated false positives under three scenarios: (i) a homogeneous rate, the assumption of the model; (ii) unstructured rates, with site-level rates drawn from a Beta distribution independently of *x*; and (iii) structured rates, which rise along a standardized gradient *w* correlated with *x*, as when an acoustically similar species has similar, but not identical, habitat preferences to the target species (Stolen et al. 2019). Under structured confusion, the site-level rate followed logit(p~10,i~) = logit(p~10~) + γFP·w~i~, with cor(w, x) = 0.7 and γFP = 1.5, so that p~10~ is the rate at the mean of *w* (Appendix S1, Figure S1). We call γFP the confusion strength.

The main experiment crossed the three scenarios with false-positive rates of 0.05 and 0.20 and with 10% or 30% of sites verified. We also added a homogeneous near-zero rate (0.01), a homogeneous sweep of verification (0--50% of sites) and, to test whether verifying more restores the environmental effect, a structured sweep from 10% to 90% of sites. This gave 23 conditions, with 100 replicates each and 300 for the ten structured conditions. The intensity experiment crossed γFP of 0.25--1.5 with cor(w, x) of 0.3, 0.7, and 1.0, and the observation-confirmation experiment crossed γFP of 0.5--1.5 with cor(w, x) of 0.7 and 1.0 and with 5--30% of automated occasions checked (Table 1; Appendix S1, Section S1.7).

## **Model evaluation**

We fitted each dataset with the Bayesian model and with the maximum-likelihood estimator occuFP of the R package unmarked v. 1.5.2 (Fiske and Chandler 2011). We scored the coverage of their 95% intervals, i.e., the fraction of replicates whose interval contains the true value (Morris et al. 2019), using the equal-tailed credible interval and the Wald confidence interval, respectively (Figure 2). A calibrated procedure returns a coverage near 0.95. Following Williams et al. (2024) and Luijken et al. (2024), we report the Monte Carlo error of coverage, which for a coverage of 0.95 is 0.022 with 100 replicates and 0.013 with 300, and archive the code that reproduces every result (https://anonymous.4open.science/r/fpcalib-15BC). We also scored the bias, the root mean squared error (RMSE), and the mean width of the 95% interval. In the checks experiment, we refitted the first 100 datasets of 17 conditions of the main experiment with crywolf and compared the constant-rate model, the practical fix, and the site random-effect model by leave-one-site-out cross-validation (LOOCV), taking a difference in expected log predictive density (ELPD) above four units as a clear preference (Sivula et al. 2025), and by a posterior predictive check (PPC) of the detections per site (Appendix S1, Sections S1.3, S1.5, and S1.7).

{{F2}}

## **Empirical example: nightjar case study**

We reanalysed the passive acoustic monitoring data on the Common Pauraque (*Nyctidromus albicollis*) of Piatti et al. (2026), which comprise 97,806 one-minute recordings made between November 2023 and February 2025 at seven sites in the Pantanal and the adjacent Cerrado, in Mato Grosso do Sul, Brazil, over 1,753 site-nights. The site-night was the occupancy unit and the recording the occasion, and a recording was a detection when at least one of its snippets reached the score threshold of the custom-trained classifier of Piatti et al. (2026). The verified data were 960 recordings drawn at random, about 1% of those at each site, and annotated by ear. A further 239 recordings, chosen using classifier scores, entered only a sensitivity analysis (Appendix S1, Section S1.9). We modelled nightly use on the nightly means of temperature and relative humidity and on the log of the illuminated fraction of the moon, true detection on two acoustic indices (BIO, Boelman et al. 2007; ACI, Pieretti et al. 2011) with a random intercept for each recorder, and the false-positive rate as a constant. We fitted this model at score thresholds of 0.2, 0.4 (the threshold that maximized F1; Piatti et al. 2026), 0.6, and 0.8 with the function fp_threshold_sweep() of crywolf. Because the estimates changed at the lowest threshold, we refitted the thresholds of 0.2 and 0.4 post hoc with the false-positive rate modelled on temperature and relative humidity.

# **Results**

Under homogeneous false positives, the Bayesian and occuFP implementations were similarly calibrated (Figure 3). The 95% interval of the Bayesian model contained the true false-positive rate in 95% of replicates and the true environmental effect in 96%, with a bias of −0.03 for the environmental effect, and occuFP had coverages of 0.94 and 0.96 and a bias of −0.02.

{{F3}}

When the false-positive rate varied among sites at random, the coverage of the rate itself fell to 0.00, as a single constant settled below the mean of the site-level rates (bias of −0.08; Figure 4a,b). Interestingly, the environmental effect was more robust, with a coverage of 0.81 (0.91--0.92 at the lower and 0.65--0.74 at the higher false-positive rate).

{{F4}}

Under structured confusion, the coverage of the false-positive rate fell to 0.04 and that of the environmental effect to 0.05. The bias of the environmental effect was +0.43 at the lower false-positive rate, so that the true effect of −0.8 was estimated near −0.37, and +0.91 at the higher rate, so that the mean estimate crossed zero (Figure 4c,d). However, this failure was not apparent from the intervals, which were slightly narrower than under homogeneous false positives (mean width 0.50--0.53, against 0.55--0.59). Interestingly, verifying more sites did little to improve the estimate (Figure 5). From 10% to 90% of sites verified, coverage rose from 0.08 to 0.20 at the lower false-positive rate and stayed at 0.00 at the higher one, and the bias fell only from +0.43 to +0.38 and from +0.91 to +0.82. The occuFP estimator failed in the same way (Appendix S1, Section S1.8).

Conversely, modelling the false-positive rate on the confusing gradient (W = *w*) restored calibration on the same datasets, with 90--97% coverage of the environmental effect and a bias of −0.04 to +0.01, against 0.00--0.23 and +0.37 to +0.93 for the constant-rate model, and recovered γFP (mean estimates of 1.49--1.52, coverage of 0.92--0.98). The failure of the constant-rate model is therefore a consequence of misspecification, not of the multiple-methods correction. The practical fix (W = *x*) recovered part of the coverage, 0.48--0.66 at the lower and 0.08--0.48 at the higher false-positive rate, reduced the bias by 34--62% and, unlike the constant-rate model, improved with verification (Figure 5). When false positives depended on the occupancy covariate exactly (*w* = *x*), its coverage was 0.96 and 0.95 at the two rates, against 0.01 and 0.00 for the constant-rate model. Surprisingly, the proxy of the confusing gradient recovered less, with coverage of 0.29--0.53 and 0.01--0.13, although it was as strongly correlated with the gradient as the occupancy covariate (Appendix S1, Section S1.8).

{{F5}}

The constant-rate model remained calibrated under weak confusion (Figure 6). At γFP of 0.25 or 0.5, it covered the environmental effect in 94--96% of replicates, with an absolute bias no larger than 0.012, at every correlation between *w* and *x*, including when false positives depended on the occupancy covariate itself. However, it failed once γFP reached 1.0, and faster the more closely *w* tracked *x*. At γFP = 1.5, its coverage fell from 0.68 to 0.13 and 0.02 as cor(w, x) rose from 0.3 to 0.7 and 1.0, with the bias reaching +0.60. The occuFP estimator followed the same pattern (Appendix S1, Section S1.8).

{{F6}}

## **Do the remedies cost precision, and do the data reveal the need for them?**

When false positives were homogeneous, the practical fix covered the environmental effect in 91--98% of replicates, against 89--97% for the constant-rate model, with intervals of nearly the same width (Appendix S1, Section S1.2). Under strong structured confusion, cross-validation preferred the practical fix by more than four units of ELPD in 94--100% of replicates, against at most 1% under homogeneous false positives, whereas the PPC flagged the constant-rate model under both structured confusion and unstructured heterogeneity (Appendix S1, Section S1.5). A site random effect on the false-positive rate, which needs no covariate, recovered more of the environmental effect under structured confusion than the practical fix did (coverage of 0.73--0.87 at the lower and 0.23--0.45 at the higher false-positive rate, against 0.48--0.63 and 0.12--0.20), but with wider intervals and slower mixing, and it did not restore nominal coverage either (Appendix S1, Section S1.3). Under observation confirmation, the constant-rate correction removed 47--100% of the bias of a model that ignored false positives at cor(w, x) = 1.0. However, at the strongest confusion with cor(w, x) = 0.7, checking 30% of occasions raised its coverage only to 0.61 and 0.18 at the two false-positive rates (Appendix S1, Section S1.1).

## **Nightjar case study**

Raising the threshold from 0.2 to 0.8 reduced the share of recordings counted as detections from 6.8% to 0.6%, and the mean false-positive rate per recording from 2.55% to 0.08% (Figure 7b). With thresholds of 0.4 to 0.8, the effects of temperature and relative humidity on nightly use were negative and close to one another. At 0.2, in contrast, the humidity effect weakened by about half and the temperature effect changed sign, to 0.17 (95% credible interval 0.05 to 0.29; Figure 7a). The fit at 0.2 also lowered the intercept of the detection rate of the verified process, whose data are the same at every threshold, from −0.82 (−1.22 to −0.46) to −1.68 (−2.02 to −1.36). Thus, the model seems to have assigned part of the additional detections to nights it then considered as used. When the false-positive rate was modelled on temperature and relative humidity, false positives at 0.2 rose with temperature (0.25 on the logit scale, 0.18 to 0.32), and the temperature effect on nightly use shrank to 0.10, with an interval that included zero, but it did not return to the negative values found at 0.4 and above (Figure 7a). Therefore, false positives that follow the temperature of the night seem to explain part, but not all, of the change at the low threshold. The sensitivity analysis with all 1,199 verified recordings gave almost the same temperature effect (Appendix S1, Section S1.9).

{{F7}}

````
