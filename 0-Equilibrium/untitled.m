close all
clear all
clc

data = importdata('IO.txt');
xlswrite('IO.xlsx', data);
